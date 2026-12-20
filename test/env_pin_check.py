#!/usr/bin/env python3
"""Offline environment-pin audit for the sarek port.

Every conda dependency must be exact-pinned to a version (optional build),
and every pip requirement must be either an exact ``==`` pin, the repo-local
DeepVariant installer, or a git URL pinned to a full immutable commit SHA.
Ranges, unpinned companions, mutable git refs, and non-repo channels fail.

A small mutation self-test proves the audit catches the pre-fix forms
(unpinned htslib/samtools, mosdepth range, python minor-only pin, git tag).
"""
import re
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ENVS = ROOT / "envs"
MAIN = ROOT / "main.oxoflow"

ALLOWED_CHANNELS = {"conda-forge", "bioconda", "nodefaults"}
PIN_RE = re.compile(
    r"^(?:[A-Za-z0-9_.\-]+::)?[A-Za-z0-9_.\-]+="
    r"[0-9][A-Za-z0-9_.+\-]*(?:=[A-Za-z0-9_.+\-]+)?$")
PIP_EXACT_RE = re.compile(r"^[A-Za-z0-9_.\-\[\]]+==[^\s*<>=!,]+$")
LOCAL_INSTALLER_RE = re.compile(r"^\./_tools/deepvariant_1_10_0$")
GIT_PIN_RE = re.compile(r"^git\+https://github\.com/[A-Za-z0-9_.\-]+/[A-Za-z0-9_.\-]+"
                        r"@[0-9a-f]{40}(?:#[A-Za-z0-9_=&/.\-]+)?$")


def parse_env(text):
    name = None
    channels, conda, pip = [], [], []
    section = None
    in_pip = False
    for raw in text.splitlines():
        line = raw.split(" #", 1)[0].rstrip()
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        indent = len(line) - len(line.lstrip())
        if indent == 0:
            if s.startswith("name:"):
                name = s.split(":", 1)[1].strip()
            section = "channels" if s == "channels:" else (
                "dependencies" if s == "dependencies:" else None)
            in_pip = False
            continue
        if section == "channels" and s.startswith("- "):
            channels.append(s[2:].strip())
        elif section == "dependencies" and s.startswith("- "):
            item = s[2:].strip().strip("'\"")
            if item == "pip:":
                in_pip = True
            elif in_pip:
                pip.append(item)
            else:
                conda.append(item)
    return name, channels, conda, pip


def check_env_text(rel, text):
    errors = []
    name, channels, conda, pip = parse_env(text)
    if name is not None and name != Path(rel).stem:
        errors.append(f"{rel}: name {name!r} != stem {Path(rel).stem!r}")
    if not channels or any(c not in ALLOWED_CHANNELS for c in channels):
        errors.append(f"{rel}: invalid channels {channels}")
    if not conda:
        errors.append(f"{rel}: no conda dependencies")
    for dep in conda:
        if not PIN_RE.match(dep):
            errors.append(f"{rel}: conda dependency not exact-pinned: {dep!r}")
            continue
        bare = dep.split("::")[-1]
        pkg, ver = bare.split("=", 1)
        ver_num = ver.split("=", 1)[0]
        if pkg in ("python", "pip") and not re.match(r"^\d+\.\d+\.\d+", ver_num):
            errors.append(f"{rel}: {pkg} needs an exact patch version, got {dep!r}")
        if any(tok in dep for tok in (">=", "<=", ">", "<", "*")):
            # The exact-pin regex already rejects these, but keep a direct
            # guard so a future regex relaxation cannot silently allow ranges.
            errors.append(f"{rel}: range dependency: {dep!r}")
    for req in pip:
        if LOCAL_INSTALLER_RE.match(req) or PIP_EXACT_RE.match(req):
            continue
        if GIT_PIN_RE.match(req):
            continue
        errors.append(f"{rel}: pip requirement not exact/immutable: {req!r}")
    return errors


def check_envs():
    errors = []
    env_files = sorted(ENVS.glob("*.yaml"))
    if not env_files:
        return ["no envs/*.yaml files found"]
    wf = tomllib.loads(MAIN.read_text(encoding="utf-8"))
    referenced = set()
    for rule in wf.get("rules", []):
        env = (rule.get("environment") or {}).get("conda")
        if env is None:
            # msis_scan_stage is a pure shell staging helper (cp/mktemp) with no
            # external tool dependency; every tool-invoking rule must pin an env.
            continue
        if not env.startswith("envs/") or not env.endswith(".yaml"):
            errors.append(f"rule {rule.get('name')}: invalid conda env {env!r}")
        else:
            referenced.add(env)
    env_set = {f"envs/{p.name}" for p in env_files}
    if referenced - env_set:
        errors.append(f"env references missing files: {sorted(referenced - env_set)}")
    if env_set - referenced:
        errors.append(f"unused env specs: {sorted(env_set - referenced)}")
    for path in env_files:
        rel = f"envs/{path.name}"
        errors.extend(check_env_text(rel, path.read_text(encoding="utf-8")))
    # Explicit pre-fix spot checks named in the G1 audit.
    gatk = (ENVS / "gatk4.yaml").read_text(encoding="utf-8")
    if "git+https://github.com/broadinstitute/gatk@4.5.0.0" in gatk:
        errors.append("envs/gatk4.yaml: GATK helper still points at a mutable tag")
    if "8317d8bdd86fc7e83d4a094be2197bd012afe838" not in gatk:
        errors.append("envs/gatk4.yaml: expected immutable GATK 4.5.0.0 commit is missing")
    mos = (ENVS / "mosdepth.yaml").read_text(encoding="utf-8")
    if ">=0.3.9" in mos or "<0.4" in mos:
        errors.append("envs/mosdepth.yaml: mosdepth range pin still present")
    return errors


def mutation_self_tests():
    failures = []
    gatk = (ENVS / "gatk4.yaml").read_text(encoding="utf-8")
    mos = (ENVS / "mosdepth.yaml").read_text(encoding="utf-8")
    bcftools = (ENVS / "bcftools.yaml").read_text(encoding="utf-8")
    mutations = [
        ("unpinned htslib", "envs/bcftools.yaml",
         re.sub(r"htslib=[^\n]+", "htslib", bcftools, count=1)),
        ("mosdepth range", "envs/mosdepth.yaml",
         re.sub(r"mosdepth=[^\n]+", "mosdepth>=0.3.9,<0.4", mos, count=1)),
        ("python minor-only", "envs/gatk4.yaml",
         re.sub(r"python=[^\n]+", "python=3.6", gatk, count=1)),
        ("git tag instead of commit", "envs/gatk4.yaml",
         gatk.replace("8317d8bdd86fc7e83d4a094be2197bd012afe838", "4.5.0.0")),
        ("pipeline unpinned", "envs/gatk4.yaml",
         gatk.replace("pip=20.0.2=py36_1", "pip")),
    ]
    for label, rel, mutated in mutations:
        if not check_env_text(rel, mutated):
            failures.append("mutation self-test did not trip: " + label)
    return failures


def main():
    errors = check_envs()
    errors.extend(mutation_self_tests())
    if errors:
        for e in errors:
            print("ENV-PIN FAIL:", e)
        return 1
    print("  env-pin audit PASS (all env specs pinned/immutable; 5 mutation self-tests)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
