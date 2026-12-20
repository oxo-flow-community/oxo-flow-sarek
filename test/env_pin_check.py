#!/usr/bin/env python3
"""Offline environment-pin and dependency-compatibility audit (Python 3.6+).

Every conda dependency must be exact-pinned; pip requirements must be exact,
repo-local, or immutable git commits.  Beyond syntax, the audit checks the
pinned package metadata snapshot in ``test/env_metadata.json`` (collected from
Anaconda API package metadata for bioconda/conda-forge linux-64/noarch) so that
exact pins whose declared dependencies contradict another exact pin in the same
spec fail the check.  It also checks that dependency version ranges declared by
exact-pinned packages do not have an empty intersection.

For an env spec with a solved closure witness in ``test/env_metadata.json``
(``closures[<env>]``, a real linux-64 dry-run solve plus its solver-visible
channel-repodata metadata in ``solver_packages``), the audit additionally
validates the whole transitive closure: every direct pin must match the solved
build, every closure package's dependency constraints must be satisfied by the
resolved closure packages (including build-string globs such as ``*_perl5``),
all constraints on a shared dependency must have a non-empty intersection, and
constraints of a mismatched direct pin are checked against the closure.  This
catches transitive conflicts (e.g. a pinned htslib requiring libzlib >=1.3
inside VEP's perl-5.32 closure) that direct-pin-vs-direct-pin checks miss.
``solver_packages`` records channel-repodata metadata as the solver sees it
(including upstream repodata patches, e.g. widened libzlib/libdeflate bounds);
the direct-pin ``packages`` table keeps the unpatched Anaconda API metadata,
which is stricter and is what the direct-pin checks above use.
"""
import json
import os
import re
from pathlib import Path

ROOT = Path(os.environ.get("SAREK_ROOT", str(Path(__file__).resolve().parents[1])))
ENVS = ROOT / "envs"
MAIN = ROOT / "main.oxoflow"
SNAPSHOT = Path(__file__).resolve().parent / "env_metadata.json"

ALLOWED_CHANNELS = {"conda-forge", "bioconda", "nodefaults"}
PIN_RE = re.compile(
    r"^(?:[A-Za-z0-9_.\-]+::)?[A-Za-z0-9_.\-]+="
    r"[0-9][A-Za-z0-9_.+\-]*(?:=[A-Za-z0-9_.+\-]+)?$")
PIP_EXACT_RE = re.compile(r"^[A-Za-z0-9_.\-\[\]]+==[^\s*<>=!,]+$")
LOCAL_INSTALLER_RE = re.compile(r"^\./_tools/deepvariant_1_10_0$")
GIT_PIN_RE = re.compile(
    r"^git\+https://github\.com/[A-Za-z0-9_.\-]+/[A-Za-z0-9_.\-]+"
    r"@[0-9a-f]{40}(?:#[A-Za-z0-9_=&/.\-]+)?$")
VERSION_RE = re.compile(r"^((?:\d+\.)*\d+)(.*)$")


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


def parse_spec(dep):
    channel = None
    if "::" in dep:
        channel, dep = dep.split("::", 1)
    parts = dep.split("=")
    name = parts[0]
    ver = parts[1] if len(parts) > 1 else None
    build = parts[2] if len(parts) > 2 else None
    return channel, name, ver, build


def vkey(ver):
    ver = ver.strip()
    m = VERSION_RE.match(ver)
    if not m:
        return ((0,), (0, ver))
    nums = tuple(int(x) for x in m.group(1).split("."))
    suffix = m.group(2)
    return (nums, (0, suffix) if suffix else (1, ""))


def pad_nums(a, b):
    n = max(len(a), len(b))
    return a + (0,) * (n - len(a)), b + (0,) * (n - len(b))


def vcmp(a, b):
    na, sa = vkey(a)
    nb, sb = vkey(b)
    na, nb = pad_nums(na, nb)
    if na != nb:
        return -1 if na < nb else 1
    if sa != sb:
        return -1 if sa < sb else 1
    return 0


def version_matches(ver, spec):
    spec = spec.strip()
    if not spec or spec == "*":
        return True
    clauses = [c.strip() for c in spec.split(",") if c.strip()]
    for clause in clauses:
        m = re.match(r"^(>=|<=|==|!=|>|<)?\s*(.+)$", clause)
        if not m:
            return False
        op = m.group(1) or "=="
        target = m.group(2).strip()
        if target.endswith(".*"):
            # Conda's trailing `X.*` matches X itself and X.<anything>
            # (e.g. 1.7.8.* matches 1.7.8; 3.12.* matches 3.12).
            base = target[:-2]
            if ver != base and not ver.startswith(base + "."):
                return False
            continue
        if "*" in target:
            pat = "^" + re.escape(target).replace(r"\*", ".*") + "$"
            if not re.match(pat, ver):
                return False
            continue
        c = vcmp(ver, target)
        if op == ">=" and c < 0:
            return False
        if op == "<=" and c > 0:
            return False
        if op == ">" and c <= 0:
            return False
        if op == "<" and c >= 0:
            return False
        if op == "==" and c != 0:
            return False
        if op == "!=" and c == 0:
            return False
    return True


def parse_dependency(dep):
    parts = dep.strip().split()
    if not parts:
        return None, ""
    name = parts[0]
    if name.startswith("__") or not re.match(r"^[A-Za-z0-9_.\-]+$", name):
        return None, ""
    if len(parts) == 1:
        return name, ""
    spec = parts[1]
    if spec.startswith("*"):
        return name, ""
    return name, spec


def parse_dep_spec(dep):
    """Parse name, version range, and optional build glob from a dep."""
    parts = dep.strip().split()
    if not parts:
        return None, "", ""
    name = parts[0]
    if name.startswith("__") or not re.match(r"^[A-Za-z0-9_.\-]+$", name):
        return None, "", ""
    vspec = parts[1] if len(parts) > 1 else ""
    if vspec.startswith("*"):
        vspec = ""
    bspec = parts[2] if len(parts) > 2 else ""
    return name, vspec, bspec


def build_matches(build, pattern):
    if not pattern or pattern == "*":
        return True
    pat = "^" + re.escape(pattern).replace(r"\*", ".*") + "$"
    return re.match(pat, build) is not None


def bounds(spec):
    """Return (lower, lower_inclusive, upper, upper_inclusive) for a range."""
    lower = None
    lower_inc = True
    upper = None
    upper_inc = True
    for clause in [c.strip() for c in spec.split(",") if c.strip()]:
        m = re.match(r"^(>=|<=|==|>|<)?\s*(.+)$", clause)
        if not m:
            return None
        op = m.group(1) or "=="
        target = m.group(2).strip()
        if "*" in target or op == "!=":
            return None
        if op in (">=", ">"):
            if lower is None or vcmp(target, lower) > 0:
                lower, lower_inc = target, (op == ">=")
            elif vcmp(target, lower) == 0:
                lower_inc = lower_inc and (op == ">=")
        elif op in ("<=", "<"):
            if upper is None or vcmp(target, upper) < 0:
                upper, upper_inc = target, (op == "<=")
            elif vcmp(target, upper) == 0:
                upper_inc = upper_inc and (op == "<=")
        elif op == "==":
            lower, lower_inc, upper, upper_inc = target, True, target, True
    return lower, lower_inc, upper, upper_inc


def ranges_compatible(spec_a, spec_b):
    ba = bounds(spec_a)
    bb = bounds(spec_b)
    if ba is None or bb is None:
        return True
    la, lai, ua, uai = ba
    lb, lbi, ub, ubi = bb
    if la is not None and lb is not None:
        c = vcmp(la, lb)
        if c < 0:
            la, lai = lb, lbi
        elif c == 0:
            lai = lai and lbi
    if ua is not None and ub is not None:
        c = vcmp(ua, ub)
        if c > 0:
            ua, uai = ub, ubi
        elif c == 0:
            uai = uai and ubi
    if la is not None and ua is not None:
        c = vcmp(la, ua)
        if c > 0 or (c == 0 and not (lai and uai)):
            return False
    return True


def snapshot_for(snapshot, name, ver, build):
    pkgs = snapshot.get("packages", {})
    if build:
        key = "%s=%s=%s" % (name, ver, build)
        entry = pkgs.get(key)
        return [entry] if entry else []
    out = []
    prefix = "%s=%s=" % (name, ver)
    for key, entry in pkgs.items():
        if key.startswith(prefix):
            out.append(entry)
    return out


def solver_for(snapshot, name, ver, build):
    pkgs = snapshot.get("solver_packages") or {}
    if build:
        key = "%s=%s=%s" % (name, ver, build)
        entry = pkgs.get(key)
        return [entry] if entry else []
    out = []
    prefix = "%s=%s=" % (name, ver)
    for key, entry in pkgs.items():
        if key.startswith(prefix):
            out.append(entry)
    return out


def check_compat(rel, conda, snapshot):
    errors = []
    direct = {}
    for dep in conda:
        channel, name, ver, build = parse_spec(dep)
        if not ver:
            continue
        if name in direct:
            errors.append("%s: duplicate direct dependency %s" % (rel, name))
        direct[name] = (ver, build)
    if not snapshot:
        return ["%s: metadata snapshot unavailable" % rel]

    exact_constraints = {}
    for name, (ver, build) in sorted(direct.items()):
        entries = snapshot_for(snapshot, name, ver, build)
        if not entries:
            errors.append(
                "%s: no metadata entry for pinned %s=%s%s" %
                (rel, name, ver, ("=" + build) if build else ""))
            continue
        if not build:
            # Version-only pin: at least one linux-64/noarch build must be
            # compatible with the other exact pins in this spec.
            usable = False
            for entry in entries:
                bad = False
                for dep in entry.get("depends", []):
                    dname, spec = parse_dependency(dep)
                    if not dname or dname not in direct or not spec:
                        continue
                    dver, _dbuild = direct[dname]
                    if not version_matches(dver, spec):
                        bad = True
                        break
                if not bad:
                    usable = True
                    break
            if not usable:
                errors.append(
                    "%s: no build of %s=%s satisfies the other pinned deps" %
                    (rel, name, ver))
            continue
        entry = entries[0]
        for dep in entry.get("depends", []):
            dname, spec = parse_dependency(dep)
            if not dname or not spec:
                continue
            if dname in direct:
                dver, _dbuild = direct[dname]
                if not version_matches(dver, spec):
                    errors.append(
                        "%s: %s=%s=%s requires %s %s, but pin is %s" %
                        (rel, name, ver, build, dname, spec, dver))
            # Collect exact-build dependency ranges for intersection checks.
            exact_constraints.setdefault(dname, []).append(
                (spec, "%s=%s" % (name, ver)))

    for dname, items in sorted(exact_constraints.items()):
        for i in range(len(items)):
            for j in range(i + 1, len(items)):
                spec_a, src_a = items[i]
                spec_b, src_b = items[j]
                if not ranges_compatible(spec_a, spec_b):
                    errors.append(
                        "%s: conflicting constraints on %s: %s wants %s, %s wants %s" %
                        (rel, dname, src_a, spec_a, src_b, spec_b))
    return errors


def check_closure(rel, conda, snapshot):
    """Validate an env spec against its recorded solved-closure witness."""
    closure = (snapshot.get("closures") or {}).get(rel)
    if closure is None:
        return []
    errors = []
    pkgs = closure.get("packages") or []
    solver = snapshot.get("solver_packages") or {}
    if not pkgs:
        return ["%s: solved closure snapshot is empty" % rel]
    closure_map = {}
    closure_entries = {}
    for key in sorted(pkgs):
        entry = solver.get(key)
        if entry is None:
            errors.append(
                "%s: closure package %s has no solver-visible metadata" % (rel, key))
            continue
        expected = "%s=%s=%s" % (
            entry.get("name"), entry.get("version"), entry.get("build"))
        if key != expected:
            errors.append(
                "%s: closure key %r does not match entry %r" % (rel, key, expected))
            continue
        cname = entry["name"]
        if cname in closure_map:
            errors.append(
                "%s: duplicate package %s in solved closure" % (rel, cname))
            continue
        closure_map[cname] = (entry["version"], entry["build"], key)
        closure_entries[key] = entry
    if errors:
        return errors

    direct = {}
    for dep in conda:
        _channel, name, ver, build = parse_spec(dep)
        direct[name] = (ver, build)
    for name, (ver, build) in sorted(direct.items()):
        target = closure_map.get(name)
        if target is None:
            errors.append(
                "%s: pinned %s is missing from the solved closure" % (rel, name))
            continue
        cver, cbuild, ckey = target
        if (ver and ver != cver) or (build and build != cbuild):
            errors.append(
                "%s: pinned %s=%s%s does not match solved closure %s" %
                (rel, name, ver, ("=" + build) if build else "", ckey))

    constraints = {}

    def add_constraints(src, depends):
        for dep in depends:
            dname, vspec, bspec = parse_dep_spec(dep)
            if not dname:
                continue
            target = closure_map.get(dname)
            if target is None:
                errors.append(
                    "%s: %s requires %s, which is missing from the solved closure" %
                    (rel, src, dname))
                continue
            tver, tbuild, tkey = target
            if vspec and not version_matches(tver, vspec):
                errors.append(
                    "%s: %s requires %s %s, but solved closure resolves %s" %
                    (rel, src, dname, vspec, tkey))
            if bspec and bspec != "*" and not build_matches(tbuild, bspec):
                errors.append(
                    "%s: %s requires %s build %s, but solved closure resolves %s" %
                    (rel, src, dname, bspec, tkey))
            if vspec:
                constraints.setdefault(dname, []).append((vspec, src))

    # Solver-visible metadata for every package in the solved closure.
    for key in sorted(closure_entries):
        add_constraints(key, closure_entries[key].get("depends", []))

    # A direct pin that differs from the witness is still checked with its
    # pinned package metadata so its transitive constraints surface as
    # conflicts against the closure, not merely as a membership mismatch.
    for name, (ver, build) in sorted(direct.items()):
        target = closure_map.get(name)
        if target is None:
            continue
        cver, cbuild, _ckey = target
        if ver == cver and (not build or build == cbuild):
            continue
        entries = solver_for(snapshot, name, ver, build) or snapshot_for(
            snapshot, name, ver, build)
        for entry in entries:
            if (entry.get("name") != name or entry.get("version") != ver
                    or (build and entry.get("build") != build)):
                continue
            src = "%s=%s=%s" % (name, entry.get("version"), entry.get("build"))
            add_constraints(src, entry.get("depends", []))

    for dname, items in sorted(constraints.items()):
        for i in range(len(items)):
            for j in range(i + 1, len(items)):
                spec_a, src_a = items[i]
                spec_b, src_b = items[j]
                if src_a == src_b:
                    continue
                if not ranges_compatible(spec_a, spec_b):
                    errors.append(
                        "%s: conflicting constraints on %s: %s wants %s, %s wants %s" %
                        (rel, dname, src_a, spec_a, src_b, spec_b))
    return errors


def check_env_text(rel, text, snapshot=None):
    errors = []
    name, channels, conda, pip = parse_env(text)
    if name is not None and name != Path(rel).stem:
        errors.append("%s: name %r != stem %r" % (rel, name, Path(rel).stem))
    if not channels or any(c not in ALLOWED_CHANNELS for c in channels):
        errors.append("%s: invalid channels %r" % (rel, channels))
    if not conda:
        errors.append("%s: no conda dependencies" % rel)
    for dep in conda:
        if not PIN_RE.match(dep):
            errors.append("%s: conda dependency not exact-pinned: %r" % (rel, dep))
            continue
        bare = dep.split("::")[-1]
        pkg, ver = bare.split("=", 1)
        ver_num = ver.split("=", 1)[0]
        if pkg in ("python", "pip") and not re.match(r"^\d+\.\d+\.\d+", ver_num):
            errors.append("%s: %s needs an exact patch version, got %r" % (rel, pkg, dep))
        if any(tok in dep for tok in (">=", "<=", ">", "<", "*")):
            errors.append("%s: range dependency: %r" % (rel, dep))
    for req in pip:
        if LOCAL_INSTALLER_RE.match(req) or PIP_EXACT_RE.match(req):
            continue
        if GIT_PIN_RE.match(req):
            continue
        errors.append("%s: pip requirement not exact/immutable: %r" % (rel, req))
    if not errors:
        errors.extend(check_compat(rel, conda, snapshot))
        errors.extend(check_closure(rel, conda, snapshot))
    return errors


def load_snapshot():
    return json.loads(SNAPSHOT.read_text(encoding="utf-8"))


def check_envs():
    errors = []
    env_files = sorted(ENVS.glob("*.yaml"))
    if not env_files:
        return ["no envs/*.yaml files found"]
    wf_text = MAIN.read_text(encoding="utf-8")
    referenced = set(re.findall(r'(?m)^\s*conda\s*=\s*"(envs/[^"]+\.yaml)"\s*$', wf_text))
    env_set = {"envs/%s" % p.name for p in env_files}
    if referenced - env_set:
        errors.append("env references missing files: %r" % sorted(referenced - env_set))
    if env_set - referenced:
        errors.append("unused env specs: %r" % sorted(env_set - referenced))
    snapshot = load_snapshot()
    unknown_closures = set(snapshot.get("closures") or {}) - env_set
    if unknown_closures:
        errors.append(
            "closure snapshots for unknown env specs: %r" % sorted(unknown_closures))
    for path in env_files:
        rel = "envs/%s" % path.name
        errors.extend(check_env_text(rel, path.read_text(encoding="utf-8"), snapshot))
    return errors


def main():
    errors = check_envs()
    if errors:
        for e in errors:
            print("ENV-PIN FAIL:", e)
        return 1
    print("  env-pin audit PASS (exact/immutable pins + metadata dependency compatibility + solved-closure transitive checks)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
