"""Adapter registry: add a repository by writing one adapter module and one line here."""

from __future__ import annotations

from .base import RepositoryAdapter
from .bvbrc import BvBrcAdapter
from .ncbi_datasets import NcbiDatasetsAdapter
from .ncbi_virus import NcbiVirusAdapter
from .pathoplexus import PathoplexusAdapter
from .reads import DdbjReadsAdapter, EnaReadsAdapter, NcbiSraReadsAdapter, ReadsAdapter

ADAPTERS: dict[str, type[RepositoryAdapter]] = {
    "ncbi_datasets": NcbiDatasetsAdapter,
    "ncbi_virus": NcbiVirusAdapter,
    "pathoplexus": PathoplexusAdapter,
    "bvbrc": BvBrcAdapter,
    "ena": EnaReadsAdapter,
    "ncbi_sra": NcbiSraReadsAdapter,
    "ddbj": DdbjReadsAdapter,
    "reads": ReadsAdapter,          # legacy group name; expands to the three raw-read repositories (see GROUPS)
}
ReadsAdapter.group_alias = True     # the bare class is a group alias / shared base, never a repository on its own

#: group name -> member repositories
GROUPS: dict[str, list[str]] = {"reads": ["ena", "ncbi_sra", "ddbj"]}
#: alternative spellings -> repository name
ALIASES: dict[str, str] = {"ncbi": "ncbi_sra", "sra": "ncbi_sra", "ncbisra": "ncbi_sra", "ddbj_sra": "ddbj", "dra": "ddbj",
                           "ddbj_search": "ddbj", "ena_sra": "ena", "ncbi_genomes": "ncbi_datasets",
                           "bv_brc": "bvbrc", "patric": "bvbrc"}
#: names that mean "every applicable repository"
ALL_NAMES = {"all", "auto"}
# Not implemented on purpose: GISAID requires user credentials and forbids redistribution; see docs/REPOSITORIES.md.


def canonical(name: str) -> str:
    key = str(name).strip().lower().replace("-", "_").replace(" ", "_")
    return ALIASES.get(key, key)


def applicable(data_types: list[str] | None = None) -> list[str]:
    """Registered repositories (no group aliases) that serve at least one of `data_types` (all when None)."""
    return [name for name, cls in sorted(ADAPTERS.items())
            if not getattr(cls, "group_alias", False)
            and (not data_types or set(data_types) & set(getattr(cls, "supported_data_types", ())))]


def expand_repositories(names: list[str] | None, data_types: list[str] | None = None) -> list[str]:
    """Turn user input into the ordered list of repositories to search.

    `all` / `auto` = every registered repository that serves at least one requested data type (groups and aliases are
    never searched twice). Comma-separated values, groups (`reads`) and aliases are accepted, so `--repository ena,ddbj`
    and `--repository ena --repository ddbj` are the same. Unknown names raise ValueError."""
    wanted = [canonical(p) for n in (names or ["all"]) for p in str(n).split(",") if p.strip()] or ["all"]
    out: list[str] = []
    for key in wanted:
        if key in ALL_NAMES:
            # `all` lists every repository (those that do not serve the data type are then reported as not_applicable);
            # `auto` keeps only the applicable ones
            out.extend(applicable(data_types if key == "auto" else None))
        elif key in GROUPS:
            out.extend(m for m in GROUPS[key] if m in ADAPTERS)
        elif key in ADAPTERS:
            out.append(key)
        else:
            raise ValueError(f"Unknown repository {key!r}. Available: all, auto, {', '.join(sorted(n for n, c in ADAPTERS.items() if not getattr(c, 'group_alias', False)))}"
                             f", or the group 'reads' (ena + ncbi_sra + ddbj)")
    return list(dict.fromkeys(out))


def get_adapter(name: str, options: dict | None = None, email: str = "") -> RepositoryAdapter:
    key = canonical(name)
    if key not in ADAPTERS:
        raise ValueError(f"Unknown repository {name!r}. Available: {', '.join(sorted(ADAPTERS))}")
    return ADAPTERS[key]((options or {}).get(key, {}), email=email)
