#!/usr/bin/env python3
"""Pre-commit release check. READ-ONLY: it never changes, stages, commits or deletes anything.

    python scripts/release_check.py            # checks what `git add -A` would stage (honours .gitignore)
    python scripts/release_check.py --staged   # checks what is already staged
    python scripts/release_check.py --list manifest.txt   # also compares against proposed_git_files.txt

Fails (exit 1) when the file set contains data, credentials, caches, logs, the old Git history,
oversized files, or lacks required documentation/tests. Prints the file list with sizes and the total.
"""
import argparse, fnmatch, os, re, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FORBIDDEN = ["*.fastq", "*.fastq.gz", "*.fq", "*.fq.gz", "*.fasta", "*.fa", "*.fna", "*.fasta.gz", "*.fna.gz", "*.sra", "*.bam", "*.cram", "*.vcf", "*.vcf.gz",
             "*.sqlite", "*.sqlite3", "*.db", "*.log", "*.part", "*.invalid", "*.invalid.*", "*.part-invalid*", "*.pyc", ".env", ".env.*", "*.pem", "*.key",
             "id_rsa*", "credentials*", "*.tmp", ".DS_Store"]
FORBIDDEN_DIRS = ["_local_archive", "_to_delete", "results", "logs", "__pycache__", ".pytest_cache", ".git", ".nextflow", "work", "previous_git_repository", ".vscode"]
REQUIRED = ["README.md", "LICENSE", "CHANGELOG.md", "CONFIGURATION.md", "config.yaml", "pyproject.toml", "requirements.txt", ".gitignore", "pipeline.py",
            "docs/REPOSITORIES.md", "docs/VALIDATION.md", "tests/conftest.py", "modules/adapters/workflow.py", "modules/adapters/taxonomy.py"]
SECRET = re.compile(r"(api[_-]?key|token|secret|passwd|password)\s*[:=]\s*['\"]?[A-Za-z0-9_\-]{16,}|BEGIN (RSA|OPENSSH|EC|PRIVATE) |ghp_[A-Za-z0-9]{20,}|AKIA[0-9A-Z]{16}")
MAX_FILE = 5 * 1024 * 1024
MAX_TOTAL = 25 * 1024 * 1024


def git(*a):
    return subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True)


def candidate_files(staged):
    if not (ROOT / ".git").exists():
        sys.exit("No .git here: run this inside the repository (after `git init`) or use scripts/prepare_release.sh --plan.")
    if staged:
        r = git("diff", "--cached", "--name-only", "-z")
        return [f for f in r.stdout.split("\0") if f]
    r = git("ls-files", "-z", "--cached", "--others", "--exclude-standard")
    return [f for f in r.stdout.split("\0") if f]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--staged", action="store_true")
    ap.add_argument("--list", help="proposed_git_files.txt to compare with")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()
    files = sorted(set(candidate_files(a.staged)))
    problems, total, sizes = [], 0, {}
    for f in files:
        p = ROOT / f
        parts = Path(f).parts
        if any(d in parts for d in FORBIDDEN_DIRS):
            problems.append(f"forbidden folder: {f}")
        base = Path(f).name
        if any(fnmatch.fnmatch(base, g) for g in FORBIDDEN):
            problems.append(f"forbidden file type: {f}")
        if not p.is_file():
            continue
        n = p.stat().st_size
        sizes[f] = n
        total += n
        if n > MAX_FILE:
            problems.append(f"file larger than {MAX_FILE // 1048576} MiB: {f} ({n} bytes)")
        if n < 2_000_000 and not f.endswith((".png", ".jpg", ".gz")):
            try:
                text = p.read_text(errors="ignore")
            except OSError:
                continue
            if SECRET.search(text) and f != "scripts/release_check.py":
                problems.append(f"possible credential in: {f}")
    if total > MAX_TOTAL:
        problems.append(f"total size {total} bytes exceeds {MAX_TOTAL}")
    for r in REQUIRED:
        if r not in files:
            problems.append(f"required file missing from the set: {r}")
    if not any(f.startswith("tests/") for f in files):
        problems.append("no tests in the set")
    if a.list and not Path(a.list).is_file():
        sys.exit(f"--list file not found: {a.list} (give the path to proposed_git_files.txt, e.g. _local_archive/proposed_git_files.txt)")
    if a.list:
        listed = {l.split(None, 1)[1].strip() for l in Path(a.list).read_text().splitlines() if l.strip() and not l.startswith("#")}
        for f in sorted(set(files) - listed):
            print(f"NOTE not in proposed list: {f}")
        for f in sorted(listed - set(files)):
            print(f"NOTE in proposed list but not in the set: {f}")
    if not a.quiet:
        for f in files:
            print(f"{sizes.get(f, 0):>9}  {f}")
    print(f"\n{len(files)} files, {total} bytes ({total / 1048576:.2f} MiB)")
    if problems:
        print("\nRELEASE CHECK FAILED:")
        for p in problems:
            print("  -", p)
        return 1
    print("RELEASE CHECK PASSED: no data files, credentials, caches, logs, old Git history or oversized files; required docs and tests present.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
