#!/usr/bin/env python3
"""Static truth table for the when/pair/sample-type scheduling logic of
main.oxoflow, cross-checked against the engine dry-run planner.

The module parses [config] and every [[rules]] block directly from
main.oxoflow, implements an independent evaluator for the `when` predicate
language and the engine's pair/group/scatter/output_pattern expansion model,
and:

1. Pins the drive-critical config defaults (drift guard).
2. Evaluates every one of the 172 rules and every `when` atom (all config.*
   keys plus wildcard.control) and requires a witness pair of scenarios that
   differ only on that atom and change a rule's running instance set.
3. Covers all 43 pair-wildcard rules: with the shipped header-only
   config/somatic_pairs.tsv they stay unexpanded and assert-gated off; with a
   filled pair sheet they expand per pair and partition paired/tumor-only
   branches by wildcard.control.
4. Compares the static model to the real engine `dry-run --json` for a
   matrix of default, pair, sample-type, scatter, annotation, aligner, UMI,
   skip-flag, germline-caller and somatic-caller scenarios (exact instance
   name and run/skip status equality).
5. Runs gate-removal mutations (static + engine spot-checks) proving the
   truth table would fail if a gate were removed or weakened.
"""
import concurrent.futures
import copy
import csv
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OXO = os.environ.get("OXO", "oxo-flow")
PAIR_WILDCARDS = [
    "experiment", "control", "tumor", "normal", "pair_id",
    "experiment_type", "tumor_type",
]
GROUP_WILDCARDS = ["group", "sample"]

# Drive-critical config defaults (all keys referenced by `when`, plus the
# runtime-shaping defaults that decide expansion/annotation/scatter paths).
EXPECTED_DEFAULTS = {
    "aligner": "bwa-mem",
    "trim_fastq": False,
    "split_fastq": 50000000,
    "split_parts": True,
    "wes": False,
    "save_output_as_bam": False,
    "joint_germline": False,
    "vep_cache_ready": False,
    "annotate_snpeff": False,
    "snpeff_data_ready": False,
    "call_haplotypecaller": True,
    "annotate_vep": True,
    "skip_fastqc": False,
    "skip_mosdepth": False,
    "skip_samtools": False,
    "skip_bcftools": False,
    "skip_vcftools": False,
    "skip_multiqc": False,
    "prepare_reference": False,
    "call_freebayes": False,
    "call_strelka": False,
    "call_manta": False,
    "call_mpileup": False,
    "call_tiddit": False,
    "call_indexcov": False,
    "call_deepvariant": False,
    "call_mutect2": False,
    "force_call_alleles": "",
    "call_strelka_somatic": False,
    "call_manta_somatic": False,
    "call_muse": False,
    "call_msisensorpro": False,
    "msisensorpro_scan_ready": False,
    "call_cnvkit": False,
    "call_lofreq": False,
    "call_ascat": False,
    "call_controlfreec": False,
    "call_msisensor2": False,
    "call_varlociraptor": False,
    "contamination_estimation": False,
    "tools_ngscheckmate": False,
    "umi_read_structure": "",
    "scatter_gatk": False,
}
PAIRS_FILE = "config/somatic_pairs.tsv"
REF_ARGS = [
    "fasta=test/fixtures/reference.fa",
    "fasta_fai=test/fixtures/reference.fa.fai",
]
FIXTURE_ARGS = [
    "dbsnp=test/fixtures/filtervarianttranches_fixture_resources.vcf.gz",
    "dbsnp_tbi=test/fixtures/filtervarianttranches_fixture_resources.vcf.gz.tbi",
    "known_snps=test/fixtures/filtervarianttranches_fixture_resources.vcf.gz",
    "known_snps_tbi=test/fixtures/filtervarianttranches_fixture_resources.vcf.gz.tbi",
    "msisensorpro_scan=test/fixtures/msisensor_scan.list",
    "contamination_resource=test/fixtures/filtervarianttranches_fixture_resources.vcf.gz",
    "contamination_resource_tbi=test/fixtures/filtervarianttranches_fixture_resources.vcf.gz.tbi",
    "vep_dir_cache=test/fixtures",
    "snpeff_db=GRCh38.99",
    "ascat_alleles=test/fixtures/G1000_alleles_hg38_chr22.txt",
    "ascat_loci=test/fixtures/G1000_loci_hg38_chr22.txt",
    "msisensor2_models=test/fixtures/models_hg19_17sites.tar.gz",
    "ngscheckmate_bed=test/fixtures/reference.fa",
]


def fail(msg):
    print("FAIL(truth table): " + msg)
    sys.exit(1)


def check(cond, msg):
    if not cond:
        fail(msg)


# ---------------------------------------------------------------------------
# Parsing main.oxoflow
# ---------------------------------------------------------------------------
def parse_value(raw):
    v = raw.strip()
    if v in ("true", "false"):
        return v == "true"
    if len(v) >= 2 and v[0] == '"' and v[-1] == '"':
        out = []
        i = 1
        while i < len(v) - 1:
            ch = v[i]
            if ch == "\\" and i + 1 < len(v) - 1:
                nxt = v[i + 1]
                out.append({"n": "\n", "t": "\t", "r": "\r",
                            '"': '"', "\\": "\\"}.get(nxt, nxt))
                i += 2
            else:
                out.append(ch)
                i += 1
        return "".join(out)
    if v.startswith("[") and v.endswith("]"):
        inner = v[1:-1].strip()
        if not inner:
            return []
        vals, cur, quoted = [], [], False
        i = 0
        while i < len(inner):
            ch = inner[i]
            if ch == '"' and (i == 0 or inner[i - 1] != "\\"):
                quoted = not quoted
                cur.append(ch)
            elif ch == "," and not quoted:
                vals.append(parse_value("".join(cur).strip()))
                cur = []
            else:
                cur.append(ch)
            i += 1
        if "".join(cur).strip():
            vals.append(parse_value("".join(cur).strip()))
        return vals
    if re.fullmatch(r"-?\d+", v):
        return int(v)
    if re.fullmatch(r"-?\d+\.\d+", v):
        return float(v)
    return v


def parse_config(text):
    body = text.split("[config]\n", 1)[1]
    body = re.split(r"(?m)^\[", body, maxsplit=1)[0]
    lines = body.splitlines()
    cfg = {}
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        i += 1
        if not line or line.startswith("#"):
            continue
        m = re.match(r"^([A-Za-z_][A-Za-z0-9_]*)\s*=\s*(.*)$", line)
        if not m:
            continue
        key, val = m.group(1), m.group(2)
        val = re.sub(r"\s+#.*$", "", val).strip()
        while val.startswith("[") and not val.endswith("]"):
            nxt = re.sub(r"\s+#.*$", "", lines[i].strip()).strip()
            i += 1
            val += " " + nxt
        cfg[key] = parse_value(val)
    return cfg


def parse_rules(text):
    starts = [m.start() for m in re.finditer(r"(?m)^\[\[rules\]\]\n", text)]
    rules = []
    for idx, start in enumerate(starts):
        end = starts[idx + 1] if idx + 1 < len(starts) else len(text)
        chunk = text[start:end]

        def strfield(key):
            m = re.search(
                r'(?m)^%s = "((?:[^"\\]|\\.)*)"' % re.escape(key), chunk)
            return parse_value('"%s"' % m.group(1)) if m else None

        name = strfield("name")
        when = strfield("when")
        output_pattern = strfield("output_pattern")

        def arrfield(key):
            m = re.search(r"(?ms)^%s = (\[.*?\])\n" % re.escape(key), chunk)
            if not m:
                return []
            return [parse_value('"%s"' % x)
                    for x in re.findall(
                        r'"((?:[^"\\]|\\.)*)"', m.group(1))]

        inp = arrfield("input")
        outp = arrfield("output")
        ms = re.search(r'shell = """\n(.*?)\n"""', chunk, re.S)
        shell = ms.group(1) if ms else ""
        scatter = None
        mat = re.search(r"(?ms)^scatter = \{(.*?)\}", chunk)
        if mat:
            body = mat.group(1)
            vm = re.search(r'variable\s*=\s*"([^"]+)"', body)
            vf = re.search(r'values_from\s*=\s*"([^"]+)"', body)
            vv = re.search(r"values\s*=\s*\[(.*?)\]", body, re.S)
            scatter = {
                "variable": vm.group(1) if vm else None,
                "values_from": vf.group(1) if vf else None,
                "values": (re.findall(r'"([^"]*)"', vv.group(1))
                           if vv else []),
            }
        expansion = inp + outp + [shell] + ([when] if when else [])
        trigger = expansion + ([output_pattern] if output_pattern else [])
        rules.append({
            "name": name, "when": when, "input": inp, "output": outp,
            "shell": shell, "output_pattern": output_pattern,
            "scatter": scatter, "expansion": expansion, "trigger": trigger,
            "block": chunk,
        })
    return rules


# ---------------------------------------------------------------------------
# Independent `when` evaluator
# ---------------------------------------------------------------------------
TOKEN_RE = re.compile(
    r"\s*(?:(\|\||&&|==|!=|>=|<=|>|<|!|\(|\))|"
    r"'((?:[^'\\]|\\.)*)'|\"((?:[^\"\\]|\\.)*)\"|"
    r"([A-Za-z_][A-Za-z0-9_.]*)|(\d+(?:\.\d+)?))")


def tokenize(expr):
    pos, toks = 0, []
    while pos < len(expr):
        if expr[pos].isspace():
            pos += 1
            continue
        m = TOKEN_RE.match(expr, pos)
        if not m:
            raise ValueError("bad when expression %r at %r"
                             % (expr, expr[pos:pos + 20]))
        pos = m.end()
        op, s1, s2, ident, num = m.groups()
        if op:
            toks.append(("op", op))
        elif s1 is not None or s2 is not None:
            toks.append(("str", s1 if s1 is not None else s2))
        elif ident is not None:
            toks.append(("id", ident))
        else:
            toks.append(("num", float(num) if "." in num else int(num)))
    return toks


def truthy(v):
    if v is None:
        return False
    if isinstance(v, bool):
        return v
    if isinstance(v, (int, float)):
        return v != 0
    if isinstance(v, str):
        return v != ""
    return bool(v)


def eval_when(expr, config, wild=None):
    wild = wild or {}
    toks = tokenize(expr)
    pos = [0]

    def peek():
        return toks[pos[0]] if pos[0] < len(toks) else None

    def pop():
        t = peek()
        pos[0] += 1
        return t

    def atom():
        t = peek()
        if t is None:
            raise ValueError("unexpected end of when expression %r" % expr)
        typ, val = t
        if typ == "op" and val == "(":
            pop()
            v = parse_or()
            if pop() != ("op", ")"):
                raise ValueError("expected ) in %r" % expr)
            return v
        if typ == "op" and val == "!":
            pop()
            return not truthy(atom())
        if typ in ("str", "num"):
            pop()
            return val
        if typ == "id":
            pop()
            if val == "true":
                return True
            if val == "false":
                return False
            if val.startswith("config."):
                return config.get(val.split(".", 1)[1], None)
            if val.startswith("wildcard."):
                return wild.get(val.split(".", 1)[1], None)
            # meta.* / bare unknown -> unbound -> false
            return None
        raise ValueError("unexpected token %r in %r" % (t, expr))

    def compare():
        left = atom()
        t = peek()
        if t and t[0] == "op" and t[1] in ("==", "!=", ">", "<", ">=", "<="):
            op = pop()[1]
            right = atom()
            if left is None or right is None:
                return False
            if op == "==":
                return left == right
            if op == "!=":
                return left != right
            if isinstance(left, bool) or isinstance(right, bool):
                return False
            try:
                if op == ">":
                    return left > right
                if op == "<":
                    return left < right
                if op == ">=":
                    return left >= right
                return left <= right
            except TypeError:
                return False
        return truthy(left)

    def parse_and():
        v = compare()
        while peek() == ("op", "&&"):
            pop()
            r = compare()
            v = truthy(v) and truthy(r)
        return v

    def parse_or():
        v = parse_and()
        while peek() == ("op", "||"):
            pop()
            r = parse_and()
            v = truthy(v) or truthy(r)
        return v

    v = parse_or()
    if pos[0] != len(toks):
        raise ValueError("trailing tokens in %r" % expr)
    return truthy(v)


# ---------------------------------------------------------------------------
# Static expansion model (mirrors the engine's documented rules)
# ---------------------------------------------------------------------------
def mentions(texts, vocab):
    for text in texts:
        for w in vocab:
            if ("{%s}" % w) in text or ("wildcard.%s" % w) in text:
                return True
    return False


def pair_combos_for(rows):
    combos = []
    for row in rows:
        control = (row.get("control") or "").strip()
        experiment = (row.get("experiment") or "").strip()
        combos.append({
            "pair_id": (row.get("pair_id") or "").strip(),
            "experiment": experiment,
            "control": control,
            "tumor": experiment,
            "normal": control,
        })
    return combos


def model_plan(rules, config, pairs):
    """Return (instances, template_of) where instances maps name->run/skip.

    pairs is a list of dicts with pair_id/experiment/control.
    The default sample group is cohort=[test, test2] (as declared in
    main.oxoflow).
    """
    pair_combos = pair_combos_for(pairs)
    group_combos = [
        {"group": "cohort", "sample": sample} for sample in ("test", "test2")
    ]
    fresh = {}
    instances = {}
    template_of = {}
    for rule in rules:
        # Deferred output_pattern consumers: reference a fresh wildcard in
        # any expansion field (own output_pattern excluded).
        if any(any(("{%s}" % w) in t for t in rule["expansion"])
               for w in fresh):
            continue
        if rule["output_pattern"]:
            for w in re.findall(r"\{([A-Za-z_][A-Za-z0-9_]*)\}",
                                rule["output_pattern"]):
                if w in PAIR_WILDCARDS or w in GROUP_WILDCARDS:
                    continue
                if w not in fresh:
                    fresh[w] = rule["name"]
        when = rule["when"] or ""
        per_instance = "wildcard." in when or "{meta." in when
        if pair_combos and mentions(rule["trigger"], PAIR_WILDCARDS):
            names, combos = [], []
            for combo in pair_combos:
                if per_instance and not eval_when(when, config, combo):
                    continue
                names.append(rule["name"] + "_" + combo["pair_id"])
                combos.append(combo)
        elif group_combos and mentions(rule["trigger"], GROUP_WILDCARDS):
            names, combos = [], []
            for combo in group_combos:
                if per_instance and not eval_when(when, config, combo):
                    continue
                names.append("%s_%s_%s" % (
                    rule["name"], combo["group"], combo["sample"]))
                combos.append(combo)
        else:
            names, combos = [rule["name"]], [{}]
        scatter = rule["scatter"]
        if scatter and scatter["values_from"]:
            key = scatter["values_from"].split(".", 1)[1]
            values = config.get(key) or []
            n2, c2 = [], []
            for name, combo in zip(names, combos):
                for value in values:
                    n2.append("%s_%s" % (name, value))
                    cc = dict(combo)
                    cc[scatter["variable"]] = value
                    c2.append(cc)
            names, combos = n2, c2
        for name, combo in zip(names, combos):
            check(name not in instances, "model duplicate instance " + name)
            instances[name] = "run" if eval_when(when, config, combo) else "skip"
            template_of[name] = rule["name"]
    return instances, template_of


def load_text():
    with open(os.path.join(ROOT, "main.oxoflow"), encoding="utf-8") as fh:
        return fh.read()


def apply_args(config, args):
    cfg = copy.deepcopy(config)
    for arg in args:
        key, value = arg.split("=", 1)
        cfg[key] = parse_value(value)
    return cfg


def rows_from_tuples(rows):
    return [{"pair_id": r[0], "experiment": r[1], "control": r[2]}
            for r in rows]


# ---------------------------------------------------------------------------
# Engine dry-run case harness
# ---------------------------------------------------------------------------
class EngineCase:
    def __init__(self, workflow_text=None, pairs=()):
        self.tmp = tempfile.mkdtemp(prefix="sarek-truth-")
        self.dir = self.tmp
        for entry in ("assets", "envs", "raw", "test"):
            os.symlink(os.path.join(ROOT, entry),
                       os.path.join(self.dir, entry))
        os.mkdir(os.path.join(self.dir, "config"))
        with open(os.path.join(self.dir, "main.oxoflow"), "w",
                  encoding="utf-8") as fh:
            fh.write(workflow_text if workflow_text is not None
                     else load_text())
        with open(os.path.join(self.dir, PAIRS_FILE), "w",
                  encoding="utf-8") as fh:
            fh.write("pair_id\texperiment\tcontrol\n")
            for row in pairs:
                fh.write("\t".join(row) + "\n")

    def dry_run(self, args=()):
        cmd = [OXO, "dry-run", "main.oxoflow", "--json"]
        for arg in args:
            cmd += ["--arg", arg]
        proc = subprocess.run(
            cmd, cwd=self.dir, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True, timeout=240)
        if proc.returncode != 0:
            fail("engine dry-run failed (%d): %s"
                 % (proc.returncode,
                    (proc.stderr or proc.stdout)[-1200:]))
        try:
            return json.loads(proc.stdout)
        except ValueError as exc:
            fail("engine dry-run did not emit JSON: %s" % exc)

    def cleanup(self):
        shutil.rmtree(self.tmp, ignore_errors=True)


def engine_plan(workflow_text, pairs, args):
    case = EngineCase(workflow_text, pairs)
    try:
        data = case.dry_run(args)
    finally:
        case.cleanup()
    plan = {e["name"]: e["status"] for e in data["plan"]}
    return data, plan


def compare_with_model(label, workflow_text, rules, config, pairs, args,
                       engine_data, static_model=True):
    cfg = apply_args(config, args)
    model, _ = model_plan(rules, cfg, rows_from_tuples(pairs))
    plan = {e["name"]: e["status"] for e in engine_data["plan"]}
    missing = sorted(set(plan) - set(model))
    extra = sorted(set(model) - set(plan))
    status_diff = sorted(n for n in set(plan) & set(model)
                         if plan[n] != model[n])
    check(not missing and not extra and not status_diff,
          "%s: model/engine plan mismatch (missing=%s extra=%s status=%s)"
          % (label, missing[:6], extra[:6], status_diff[:6]))
    check(engine_data.get("runnable") is True,
          "%s: engine plan unexpectedly not runnable: %s"
          % (label, engine_data.get("blocked")))
    return model, plan


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
def check_defaults(config, text):
    for key, expected in EXPECTED_DEFAULTS.items():
        check(key in config, "config default missing: %s" % key)
        check(config[key] == expected,
              "config default drift: %s=%r expected %r"
              % (key, config[key], expected))
    check('pairs_file = "config/somatic_pairs.tsv"' in text,
          "pairs_file declaration drift")
    pairs_path = os.path.join(ROOT, PAIRS_FILE)
    with open(pairs_path, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    check(rows == [], "shipped config/somatic_pairs.tsv must be header-only")
    check(config["chromosomes"][0] == "chr1"
          and len(config["chromosomes"]) == 25,
          "config.chromosomes drift (scatter domain)")


def check_atoms_and_witnesses(rules, config):
    when_atoms = set()
    config_atoms = set()
    for rule in rules:
        for atom in re.findall(r"(?:config|wildcard)\.[A-Za-z0-9_]+",
                               rule["when"] or ""):
            when_atoms.add(atom)
            if atom.startswith("config."):
                config_atoms.add(atom.split(".", 1)[1])
    for key in config_atoms:
        check(key in config, "when references undefined config key: " + key)
    check("wildcard.control" in when_atoms,
          "wildcard.control atom missing from when predicates")
    check(len(when_atoms) == 44,
          "when atom set drifted: expected 44 atoms (43 config + "
          "wildcard.control), got %d: %s"
          % (len(when_atoms), sorted(when_atoms)))

    bool_keys = []
    for atom in sorted(when_atoms):
        if not atom.startswith("config."):
            continue
        key = atom.split(".", 1)[1]
        if isinstance(config[key], bool):
            bool_keys.append(key)
    check(len(bool_keys) == 39,
          "expected 39 boolean config atoms, got %d" % len(bool_keys))

    domain = {
        "aligner": ["bwa-mem", "bwa-mem2"],
        "umi_read_structure": ["", "3M2S+T"],
        "force_call_alleles": ["", "test/fixtures/alleles.vcf.gz"],
        "split_fastq": [0, 50000000],
    }

    def candidate_values(key):
        if key in domain:
            return domain[key]
        if isinstance(config[key], bool):
            return [False, True]
        return [config[key], "x"]

    def rule_config_atoms(rule):
        return sorted(set(
            a.split(".", 1)[1]
            for a in re.findall(r"config\.[A-Za-z0-9_]+",
                                rule["when"] or "")))

    def witness(target_atom):
        if target_atom == "wildcard.control":
            for rule in rules:
                if "wildcard.control" not in (rule["when"] or ""):
                    continue
                others = rule_config_atoms(rule)
                other_bools = [k for k in others
                               if isinstance(config[k], bool)]
                # enable every other boolean in the predicate
                test_pairs = [
                    {"pair_id": "pair1", "experiment": "test",
                     "control": "test2"},
                    {"pair_id": "pair1", "experiment": "test",
                     "control": ""},
                ]
                for target_cfg in [False, True]:
                    cfg = apply_args(config, [])
                    for k in other_bools:
                        cfg[k] = True
                    cfg[test_pairs[0]["control"] and "pair_id"] = "pair1"
                    # Only compare scenarios where config is fixed: build
                    # each pair separately and check the rule's running set.
                    results = []
                    for p in test_pairs:
                        sub = [rule] if not mentions(
                            rule["trigger"], PAIR_WILDCARDS) else [rule]
                        m, _ = model_plan(sub, cfg, [p])
                        running = sorted(n for n, s in m.items()
                                         if s == "run")
                        results.append(running)
                    if results[0] != results[1]:
                        return rule["name"], test_pairs, others, cfg
            return None
        target_key = target_atom.split(".", 1)[1]
        rules_with = [
            r for r in rules
            if re.search(r"config\.%s\b" % re.escape(target_key),
                         r["when"] or "")]
        check(rules_with,
              "no rule references atom config.%s" % target_key)
        vals = candidate_values(target_key)
        for rule in rules_with:
            atoms = rule_config_atoms(rule)
            others = [k for k in atoms if k != target_key]
            # Enumerate candidate values for the other config atoms.
            combos = [[]]
            for k in others:
                combos = [c + [v] for c in combos
                          for v in candidate_values(k)]
            use_pairs = (rows_from_tuples([("pair1", "test", "test2"),
                                           ("tumoronly", "test", "")])
                         if mentions(rule["trigger"], PAIR_WILDCARDS) else [])
            for combo_vals in combos:
                base = apply_args(config, [])
                for k, v in zip(others, combo_vals):
                    base[k] = v
                running_sets = []
                for tv in vals:
                    cfg = copy.deepcopy(base)
                    cfg[target_key] = tv
                    m, _ = model_plan([rule], cfg, use_pairs)
                    running_sets.append(sorted(n for n, s in m.items()
                                               if s == "run"))
                if running_sets[0] != running_sets[1]:
                    return rule["name"], vals, others, base
        return None

    witnesses = {}
    for atom in sorted(when_atoms):
        w = witness(atom)
        check(w is not None,
              "no decisive witness scenario toggles atom " + atom)
        witnesses[atom] = w
    return when_atoms, witnesses


def check_pair_rules(rules, config):
    pair_rules = [r for r in rules
                  if mentions(r["trigger"], PAIR_WILDCARDS)]
    check(len(pair_rules) == 43,
          "expected 43 pair-wildcard rules, got %d (rule drift; update "
          "inventory/truth table)" % len(pair_rules))
    # Header-only pairs: none of the pair rules are expanded; every template
    # is present once and skipped by its when gate.
    inst, template_of = model_plan(rules, config, [])
    for rule in pair_rules:
        check(rule["name"] in inst,
              "no-pairs: pair rule template missing from plan: " + rule["name"])
        check(inst[rule["name"]] == "skip",
              "no-pairs: pair rule not skipped: " + rule["name"])
        check(rule["name"] in template_of.values(),
              "no-pairs: pair rule expanded unexpectedly: " + rule["name"])
    # Even with every call flag forced on, a header-only pair sheet must
    # keep every pair-wildcard rule gated off (no phantom instances).
    call_flags = [k for k in config
                  if (k.startswith("call_") and isinstance(config[k], bool))
                  or k in ("contamination_estimation", "tools_ngscheckmate")]
    cfg = apply_args(config, ["%s=true" % k for k in call_flags])
    inst_on, template_of_on = model_plan(rules, cfg, [])
    check(len(inst_on) == len(inst) == 579,
          "no-pairs with all call flags: instance count drifted (%d)"
          % len(inst_on))
    for rule in pair_rules:
        count = sum(1 for t in template_of_on.values()
                    if t == rule["name"])
        check(count == 1 and rule["name"] in inst_on,
              "no-pairs with all flags: pair rule expanded: " + rule["name"])
        check(inst_on[rule["name"]] == "skip",
              "no-pairs with all flags: pair rule runnable: " + rule["name"])
    # One pair row: paired rules expand for pair1; tumor-only rules do not.
    pair_rows = [("pair1", "test", "test2")]
    cfg = apply_args(config, [
        "call_mutect2=true", "call_freebayes=true", "call_cnvkit=true",
    ])
    inst_pair, template_of_pair = model_plan(
        rules, cfg, rows_from_tuples(pair_rows))
    check("gatk_mutect2_paired_pair1" in inst_pair
          and inst_pair["gatk_mutect2_paired_pair1"] == "run",
          "pair fixture: gatk_mutect2_paired_pair1 not runnable")
    check("gatk_mutect2_tumor_only_pair1" not in inst_pair,
          "pair fixture: paired row wrongly instantiated tumor-only rule")
    check("cnvkit_batch_pair1" in inst_pair
          and inst_pair["cnvkit_batch_pair1"] == "run",
          "pair fixture: cnvkit paired expansion missing")
    # Tumor-only row (empty control): tumor-only expanded, paired gated off
    # for that pair.
    inst_to, _ = model_plan(
        rules, cfg, rows_from_tuples([("tumoronly", "test", "")]))
    check("gatk_mutect2_tumor_only_tumoronly" in inst_to
          and inst_to["gatk_mutect2_tumor_only_tumoronly"] == "run",
          "tumor-only fixture: tumor-only rule not runnable")
    check("gatk_mutect2_paired_tumoronly" not in inst_to,
          "tumor-only fixture: paired rule wrongly instantiated")
    return pair_rules


def check_rule_inventory(rules, config):
    check(len(rules) == 172,
          "expected 172 rule templates, got %d" % len(rules))
    inst, template_of = model_plan(rules, config, [])
    check(len(inst) == 579,
          "default plan instance count drifted: %d != 579" % len(inst))
    run = sum(1 for v in inst.values() if v == "run")
    skip = sum(1 for v in inst.values() if v == "skip")
    check((run, skip) == (36, 543),
          "default plan run/skip drift: %d/%d != 36/543" % (run, skip))
    seen_templates = set(template_of.values())
    pair_names = set(r["name"] for r in rules
                     if mentions(r["trigger"], PAIR_WILDCARDS))
    deferred = sorted(r["name"] for r in rules
                      if r["name"] not in seen_templates
                      and r["name"] not in pair_names)
    check(deferred == ["bwa_mem2_split", "bwa_mem_split"],
          "deferred output_pattern consumers drifted: %s" % deferred)
    check(len(seen_templates | set(deferred)) == 172,
          "not every rule template accounted for in default plan")
    # Exactly the 19 templates with running default instances are the live
    # default path; 17 sample-expanded (x2) + 2 cohort singletons.
    running_templates = set(template_of[n] for n, s in inst.items()
                            if s == "run")
    check(len(running_templates) == 19,
          "default live rule template count drifted: %d"
          % len(running_templates))
    return inst, template_of, deferred


def engine_matrix():
    # (label, pairs, args) -- all runnable on fixtures. Covers default, pair
    # and sample-type fan-out, somatic callers, joint germline, scatter,
    # WES/BAM/aligner/UMI/skip branches, annotation gates and all germline
    # callers.
    pair_both = [("pair1", "test", "test2"), ("tumoronly", "test", "")]
    scenarios = [
        ("default", [], []),
        ("pair-default", [("pair1", "test", "test2")], []),
        ("pair-mutect2", pair_both, ["call_mutect2=true"] + FIXTURE_ARGS),
        ("pair-somatic-all", pair_both, [
            "call_mutect2=true", "call_strelka_somatic=true",
            "call_manta_somatic=true", "call_muse=true",
            "call_msisensorpro=true", "call_cnvkit=true",
            "call_ascat=true", "call_controlfreec=true",
            "call_msisensor2=true",
        ] + FIXTURE_ARGS + REF_ARGS),
        ("pair-freebayes-mpileup-tiddit", pair_both, [
            "call_freebayes=true", "call_mpileup=true",
            "call_tiddit=true",
        ] + FIXTURE_ARGS),
        ("somatic-flags-no-pairs", [], [
            "call_mutect2=true", "call_strelka_somatic=true",
            "call_manta_somatic=true", "call_muse=true",
            "call_msisensorpro=true", "call_cnvkit=true",
            "call_ascat=true", "call_controlfreec=true",
            "call_msisensor2=true", "call_freebayes=true",
            "call_mpileup=true", "call_tiddit=true",
        ] + FIXTURE_ARGS + REF_ARGS),
        ("joint-germline", [], ["joint_germline=true"]
         + FIXTURE_ARGS + REF_ARGS),
        ("scatter-gatk", [], ["scatter_gatk=true"]
         + FIXTURE_ARGS + REF_ARGS),
        ("wes", [], ["wes=true"]),
        ("bam-mode", [], [
            "save_output_as_bam=true", "alignment_ext=bam",
            "recal_index_ext=bam.bai",
        ]),
        ("aligner-bwa-mem2", [], ["aligner=bwa-mem2"]),
        ("umi-single-part", [], [
            "umi_read_structure=3M2S+T", "split_parts=false",
            "mapped_bam=0001",
        ]),
        ("skip-flags", [], [
            "skip_fastqc=true", "skip_mosdepth=true",
            "skip_samtools=true", "skip_bcftools=true",
            "skip_vcftools=true", "skip_multiqc=true",
        ]),
        ("annotation-gates", [], [
            "vep_cache_ready=true", "annotate_snpeff=true",
            "snpeff_data_ready=true", "snpeff_db=GRCh38.99",
        ] + FIXTURE_ARGS + REF_ARGS),
        ("freebayes-annotation", [], [
            "call_freebayes=true", "vep_cache_ready=true",
            "annotate_snpeff=true", "snpeff_data_ready=true",
            "snpeff_db=GRCh38.99",
        ] + FIXTURE_ARGS + REF_ARGS),
        ("germline-all-callers", [], [
            "call_freebayes=true", "call_strelka=true",
            "call_manta=true", "call_mpileup=true", "call_tiddit=true",
            "call_indexcov=true", "call_deepvariant=true",
            "call_lofreq=true", "tools_ngscheckmate=true",
            "prepare_reference=true",
        ] + REF_ARGS + FIXTURE_ARGS),
    ]
    return scenarios


def _run_scenario(workflow_text, scenario):
    label, pairs, args = scenario
    data, _ = engine_plan(workflow_text, pairs, args)
    return label, pairs, args, data


def check_engine_scenarios(text, rules, config):
    scenarios = engine_matrix()
    # Each scenario renders an isolated temp working directory and invokes
    # the engine dry-run independently. Run them in a small bounded pool so
    # the suite stays well inside CI's timeout; comparisons stay sequential.
    workers = min(4, max(1, os.cpu_count() or 1), len(scenarios))
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(
            lambda scenario: _run_scenario(text, scenario), scenarios))
    for label, pairs, args, data in results:
        compare_with_model(label, text, rules, config, pairs, args, data)
    # The truth table's static model must also reproduce the default plan's
    # exact deferred and pair-rule counts (already asserted); these engine
    # runs cross-check every name/status in all 16 scenarios.
    return len(scenarios)


def check_mutations(text, rules, config):
    """Gate-removal mutations: each mutated workflow must be rejected by the
    same assertions the truth table uses (i.e. plan/status changes)."""
    checks = 0

    def mutate_rule(rule_name, old, new):
        mutated = text
        # replace within the named rule block only
        starts = [m.start() for m in re.finditer(r"(?m)^\[\[rules\]\]\n",
                                                 mutated)]
        for i, st in enumerate(starts):
            end = starts[i + 1] if i + 1 < len(starts) else len(mutated)
            chunk = mutated[st:end]
            if re.search(r'(?m)^name = "%s"' % re.escape(rule_name), chunk):
                check(old in chunk,
                      "mutation target missing in %s: %r"
                      % (rule_name, old))
                new_chunk = chunk.replace(old, new, 1)
                return mutated[:st] + new_chunk + mutated[end:]
        fail("mutation rule not found: " + rule_name)

    # 1. Remove the VEP cache gate -> VEP rules become runnable in the default
    # plan (static model + engine spot-check).
    mtext = mutate_rule("ensemblvep_vep", 'when = "', 'when = "true || ')
    m_rules = parse_rules(mtext)
    m_inst, _ = model_plan(m_rules, config, [])
    check(m_inst.get("ensemblvep_vep_cohort_test") == "run",
          "VEP gate-removal mutation not detected by model")
    data, _ = engine_plan(mtext, [], [])
    check(any(e["name"] == "ensemblvep_vep_cohort_test"
              and e["status"] == "run" for e in data["plan"]),
          "VEP gate-removal mutation not detected by engine")
    checks += 1

    # 2. Remove the fastp split_parts gate -> fastp_split runs by default,
    # changing the default-run set.
    mtext = mutate_rule("fastp_split", 'when = "', 'when = "true || ')
    m_inst, _ = model_plan(parse_rules(mtext), config, [])
    check(m_inst.get("fastp_split_cohort_test") == "run",
          "fastp_split gate-removal mutation not detected")
    checks += 1

    # 3. Remove the pair control guard on the paired Mutect2 rule with a
    # filled pair sheet: the tumor-only row must now instantiate the paired
    # rule (paired/tumor-only partition broken).
    mtext = mutate_rule(
        "gatk_mutect2_paired", "&& wildcard.control != ''", "")
    m_inst, _ = model_plan(
        parse_rules(mtext),
        apply_args(config, ["call_mutect2=true"]),
        rows_from_tuples([("tumoronly", "test", "")]))
    check("gatk_mutect2_paired_tumoronly" in m_inst,
          "paired Mutect2 wildcard.control gate removal not detected")
    checks += 1

    # 4. Remove the joint_germline gate on GenomicsDBImport: it becomes
    # runnable with joint_germline=false.
    mtext = mutate_rule(
        "gatk_genomicsdbimport", "config.joint_germline && ", "")
    m_inst, _ = model_plan(parse_rules(mtext), config, [])
    check(m_inst.get("gatk_genomicsdbimport") == "run",
          "GenomicsDB joint_germline gate removal not detected")
    checks += 1

    # 5. Remove the scatter_gatk gate on HaplotypeCaller: both the non-scatter
    # and scatter branches run in one plan.
    mtext = mutate_rule(
        "gatk_haplotypecaller", "&& !config.scatter_gatk", "")
    m_inst, _ = model_plan(
        parse_rules(mtext), apply_args(config, ["scatter_gatk=true"]), [])
    check("gatk_haplotypecaller_cohort_test" in m_inst
          and m_inst["gatk_haplotypecaller_cohort_test"] == "run",
          "HaplotypeCaller scatter_gatk gate removal not detected")
    checks += 1

    # 6. Remove the vep_cache_ready gate on VEP: runnable without cache.
    mtext = mutate_rule(
        "ensemblvep_vep", "&& config.vep_cache_ready", "")
    m_inst, _ = model_plan(parse_rules(mtext), config, [])
    check(m_inst.get("ensemblvep_vep_cohort_test") == "run",
          "VEP vep_cache_ready gate removal not detected")
    checks += 1

    # 7. Pair rule force-on with no pair rows: replacing its when with true
    # would make the unexpanded pair template runnable (the truth table
    # asserts skip for all 43 pair templates).
    mtext = mutate_rule("cnvkit_batch", "when = \"", 'when = "true || ')
    m_inst, _ = model_plan(parse_rules(mtext), config, [])
    check(m_inst.get("cnvkit_batch") == "run",
          "cnvkit no-pair gate-removal mutation not detected")
    checks += 1

    return checks


def main():
    text = load_text()
    config = parse_config(text)
    rules = parse_rules(text)
    check_defaults(config, text)
    atoms, witnesses = check_atoms_and_witnesses(rules, config)
    check_pair_rules(rules, config)
    inst, template_of, deferred = check_rule_inventory(rules, config)
    n_scen = check_engine_scenarios(text, rules, config)
    n_mut = check_mutations(text, rules, config)
    print("truth table PASS: %d rules, %d when atoms, %d engine scenarios, "
          "%d gate mutations"
          % (len(rules), len(atoms), n_scen, n_mut))


if __name__ == "__main__":
    main()
