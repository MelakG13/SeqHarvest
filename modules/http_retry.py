"""HTTP retry classification shared by the download manager.

The policy is deliberately conservative about HTTP 403:

* 429 and 5xx/408 are transient: retry with exponential backoff, and honour a
  ``Retry-After`` header (seconds or HTTP-date) when the server sends one.
* 403 is retried only when there is evidence that the restriction is transient
  (a ``Retry-After`` header, an exhausted rate-limit header, rate-limit wording
  in the body, or an earlier successful request to the same host in this run).
  Without such evidence a small, configurable number of confirmation retries is
  allowed (default 1; set to 0 to fail immediately).  This lets a one-off
  front-end 403 recover without hammering a genuine access restriction.
* 401, 404, 410 and every other 4xx are permanent and fail at once.

Nothing here tries to bypass authentication or access controls: a persistent
403/401 is reported as an access error and the file is left undownloaded.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime

RATE_LIMIT_WORDS = (
    "rate limit",
    "rate-limit",
    "ratelimit",
    "too many requests",
    "too many connections",
    "temporarily",
    "try again",
    "throttl",
    "slow down",
    "quota",
)


@dataclass
class RetryPolicy:
    backoff_initial: float = 1.0
    backoff_max: float = 30.0
    retry_after_max: float = 300.0
    max_429_retries: int = 6
    max_403_retries: int = 3
    retry_403_unverified: int = 1
    verification_retries: int = 2

    def validate(self) -> "RetryPolicy":
        if self.backoff_initial < 0 or self.backoff_max < self.backoff_initial:
            raise ValueError("Download backoff settings are invalid")
        for name in (
            "retry_after_max",
            "max_429_retries",
            "max_403_retries",
            "retry_403_unverified",
            "verification_retries",
        ):
            if getattr(self, name) < 0:
                raise ValueError(f"{name} cannot be negative")
        return self

    @classmethod
    def from_config(cls, download: dict | None, **base) -> "RetryPolicy":
        d = download or {}
        policy = cls(**base)
        mapping = {
            "retry_after_max_seconds": ("retry_after_max", float),
            "max_429_retries": ("max_429_retries", int),
            "max_403_retries": ("max_403_retries", int),
            "retry_403_unverified": ("retry_403_unverified", int),
            "max_verification_retries": ("verification_retries", int),
        }
        for key, (attr, cast) in mapping.items():
            if d.get(key) is not None:
                setattr(policy, attr, cast(d[key]))
        return policy.validate()


@dataclass
class HttpDecision:
    retry: bool
    delay: float
    kind: str  # rate_limited | transient_403 | unverified_403 | server_error | permanent
    reason: str
    status: int | None = None


@dataclass
class HttpTrace:
    """Per-run record of what the transport layer did."""

    events: list[dict] = field(default_factory=list)
    retries: int = 0
    last_status: int | None = None
    outcome: str = ""

    def add(self, **event) -> None:
        self.events.append(event)

    def summary(self) -> dict:
        return {
            "last_status": self.last_status,
            "retries": self.retries,
            "outcome": self.outcome,
            "events": self.events[-20:],
        }


def parse_retry_after(value, now: datetime | None = None) -> float | None:
    """Seconds to wait from a Retry-After value (delta-seconds or HTTP-date)."""
    if value is None:
        return None
    text = str(value).strip()
    if not text:
        return None
    try:
        seconds = float(text)
        return seconds if seconds >= 0 else None
    except ValueError:
        pass
    try:
        when = parsedate_to_datetime(text)
    except (TypeError, ValueError):
        return None
    if when is None:
        return None
    if when.tzinfo is None:
        when = when.replace(tzinfo=timezone.utc)
    current = now or datetime.now(timezone.utc)
    return max(0.0, (when - current).total_seconds())


def _header(headers, name: str):
    try:
        for key in headers:
            if str(key).lower() == name.lower():
                return headers[key]
    except TypeError:
        pass
    return None


def transient_403_evidence(headers, body: str, host_succeeded: bool) -> str:
    """Return a short description of evidence that a 403 is transient, else ''."""
    if parse_retry_after(_header(headers, "Retry-After")) is not None:
        return "Retry-After header present"
    remaining = _header(headers, "X-RateLimit-Remaining") or _header(
        headers, "RateLimit-Remaining"
    )
    try:
        if remaining is not None and float(remaining) <= 0:
            return "rate-limit headers show the quota is exhausted"
    except (TypeError, ValueError):
        pass
    lowered = (body or "").lower()
    for word in RATE_LIMIT_WORDS:
        if word in lowered:
            return f"response text mentions '{word}'"
    if host_succeeded:
        return "earlier request to the same host succeeded in this run"
    return ""


def decide(
    status: int | None,
    headers,
    body: str,
    attempt: int,
    counters: dict,
    policy: RetryPolicy,
    host_succeeded: bool = False,
) -> HttpDecision:
    """Decide whether to retry an HTTP error.

    ``counters`` is mutated: it tracks how many 429 / 403 retries have been
    spent for the current file so the limits are per file, not per process.
    """
    backoff = min(policy.backoff_initial * (2 ** attempt), policy.backoff_max)
    retry_after = parse_retry_after(_header(headers, "Retry-After"))
    if retry_after is not None:
        retry_after = min(retry_after, policy.retry_after_max)
    delay = max(backoff, retry_after or 0.0)

    if status == 429:
        used = counters.get("429", 0)
        if used >= policy.max_429_retries:
            return HttpDecision(False, 0.0, "rate_limited",
                                f"HTTP 429 persisted after {used} retries", status)
        counters["429"] = used + 1
        return HttpDecision(True, delay, "rate_limited",
                            "HTTP 429 rate limited"
                            + (f"; Retry-After {retry_after:g}s" if retry_after is not None else ""),
                            status)
    if status == 403:
        evidence = transient_403_evidence(headers, body, host_succeeded)
        if evidence:
            used = counters.get("403", 0)
            if used >= policy.max_403_retries:
                return HttpDecision(False, 0.0, "transient_403",
                                    f"HTTP 403 persisted after {used} retries ({evidence})", status)
            counters["403"] = used + 1
            return HttpDecision(True, delay, "transient_403",
                                f"HTTP 403 treated as transient: {evidence}", status)
        used = counters.get("403u", 0)
        if used >= policy.retry_403_unverified:
            return HttpDecision(False, 0.0, "permanent",
                                "HTTP 403 forbidden with no sign of a transient restriction; "
                                "treated as an access error", status)
        counters["403u"] = used + 1
        return HttpDecision(True, delay, "unverified_403",
                            "HTTP 403 without transient evidence; one confirmation retry", status)
    if status is not None and (status == 408 or status >= 500):
        return HttpDecision(True, delay, "server_error", f"HTTP {status} server error", status)
    if status is not None and 400 <= status < 500:
        return HttpDecision(False, 0.0, "permanent", f"HTTP {status} is not retryable", status)
    return HttpDecision(True, delay, "network", "network or protocol error", status)
