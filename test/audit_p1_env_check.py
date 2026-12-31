#!/usr/bin/env python3
"""Static checks for the P1 snpEff environment fix (S-P1-7).

Every snpEff rule shell in main.oxoflow invokes bgzip and tabix for the
published VCF (.vcf.gz + .tbi).  Upstream nf-core/sarek runs those from the
separate HTSLIB_BGZIPTABIX environment (htslib + xz), while the port's
envs/snpeff.yaml previously pinned only snpeff, relying on host/stub binaries.
This check asserts that all snpEff rules use envs/snpeff.yaml and that the
spec pins htslib (which ships bgzip/tabix) and xz (runtime liblzma) explicitly.
It honours SAREK_ROOT so mutation self-tests can prove a spec without either
pin fails.
"""
import json
import os
import re
import sys

ROOT = os.environ.get("SAREK_ROOT") or os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))
WORKFLOW = os.path.join(ROOT, "main.oxoflow")
ENV_SPEC = os.path.join(ROOT, "envs", "snpeff.yaml")
METADATA = os.path.join(ROOT, "test", "env_metadata.json")

HTSLIB_PIN = "bioconda::htslib=1.24=ha79157c_0"
XZ_PIN = "conda-forge::xz=5.8.5=h82af818_0"

errors = []


def check(cond, msg):
    if not cond:
        errors.append(msg)


env_text = open(ENV_SPEC, encoding="utf-8").read()
deps = []
in_deps = False
for raw in env_text.splitlines():
    line = re.sub(r"\s+#.*$", "", raw).strip()
    if not line:
        continue
    if line == "dependencies:":
        in_deps = True
        continue
    if in_deps and line.startswith("- "):
        deps.append(line[2:].strip())
    elif not line.startswith("- "):
        in_deps = False

check(HTSLIB_PIN in deps,
      "envs/snpeff.yaml must pin %s (provides bgzip/tabix)" % HTSLIB_PIN)
check(XZ_PIN in deps,
      "envs/snpeff.yaml must pin %s (liblzma runtime for htslib)" % XZ_PIN)
check(len(deps) >= 3,
      "envs/snpeff.yaml must keep snpeff plus both support pins")
if errors:
    for e in errors:
        print("FAIL(audit_p1_env_check): " + e)
    sys.exit(1)

# Metadata must have compatibility records for every exact pin; env_pin_check
# runs separately in the suite, but assert the records here so a mutant that
# drops a pin is ambiguous only in the intended way and an added pin without
# metadata is caught by the same check.
metadata = json.load(open(METADATA, encoding="utf-8"))
pkg_keys = (
    "htslib=1.24=ha79157c_0",
    "xz=5.8.5=h82af818_0",
)
for key in pkg_keys:
    entry = metadata.get("packages", {}).get(key)
    check(entry is not None,
          "test/env_metadata.json packages missing exact pin record %s" % key)
    if entry is not None:
        if key.startswith("htslib="):
            check(entry.get("name") == "htslib",
                  "metadata %s name is %r" % (key, entry.get("name")))
        if key.startswith("xz="):
            check(entry.get("name") == "xz",
                  "metadata %s name is %r" % (key, entry.get("name")))

# Every snpEff rule must use envs/snpeff.yaml and invoke bgzip + tabix.
text = open(WORKFLOW, encoding="utf-8").read()
starts = [m.start() for m in re.finditer(r"(?m)^\[\[rules\]\]\n", text)]
snpeff_rules = []
for idx, st in enumerate(starts):
    end = starts[idx + 1] if idx + 1 < len(starts) else len(text)
    chunk = text[st:end]
    m = re.search(r'(?m)^name = "([^"]+)"', chunk)
    if not m:
        continue
    name = m.group(1)
    env_m = re.search(r'conda = "([^"]+)"', chunk)
    env_ref = env_m.group(1) if env_m else ""
    shell_m = re.search(r'shell = """\n(.*?)\n"""', chunk, re.S)
    shell = shell_m.group(1) if shell_m else ""
    uses_bgzip = "bgzip " in shell
    uses_tabix = "tabix " in shell
    snpeff_args = "{config.snpeff_db} -nodownload -canon -v -csvStats" in shell
    if env_ref == "envs/snpeff.yaml" or name.startswith("snpeff_"):
        snpeff_rules.append((name, env_ref, uses_bgzip, uses_tabix, snpeff_args))

check(len(snpeff_rules) == 10,
      "expected 10 snpEff rules, found %d" % len(snpeff_rules))
for name, env_ref, uses_bgzip, uses_tabix, snpeff_args in snpeff_rules:
    check(env_ref == "envs/snpeff.yaml",
          "%s must use envs/snpeff.yaml, uses %r" % (name, env_ref))
    check(uses_bgzip,
          "%s shell must invoke bgzip (schema change: update this check)" % name)
    check(uses_tabix,
          "%s shell must invoke tabix (schema change: update this check)" % name)
    check(snpeff_args,
          "%s shell must pass upstream snpEff args "
          "'-nodownload -canon -v' before -csvStats" % name)

if errors:
    for e in errors:
        print("FAIL(audit_p1_env_check): " + e)
    sys.exit(1)

print("  envs/snpeff.yaml pins %s + %s; all %d snpEff rules invoke bgzip/tabix"
      " with upstream -nodownload -canon -v args"
      % (HTSLIB_PIN, XZ_PIN, len(snpeff_rules)))
print("audit P1 snpEff environment check PASS")
