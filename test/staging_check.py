#!/usr/bin/env python3
"""Offline static checks for scratch output staging in main.oxoflow.

Python 3.6-compatible (no tomllib): parses raw rule shells with regex/shlex.
"""
import re
import shlex
import sys

errors = []


def fail(msg):
    errors.append(msg)


text = open('main.oxoflow').read()
starts = [m.start() for m in re.finditer(r'(?m)^\[\[rules\]\]\n', text)]
rules = {}
for idx, start in enumerate(starts):
    end = starts[idx + 1] if idx + 1 < len(starts) else len(text)
    chunk = text[start:end]
    mname = re.search(r'^name = "([^"]+)"', chunk, re.M)
    mshell = re.search(r'shell = """\n(.*?)\n"""', chunk, re.S)
    if mname and mshell:
        rules[mname.group(1)] = mshell.group(1)

for required in ('fastqc', 'fastp', 'fastp_split', 'fastp_umi'):
    if required not in rules:
        fail('missing rule: ' + required)

if not errors:
    fq = rules['fastqc']
    if '--outdir "$SCRATCH/res"' not in fq:
        fail('fastqc: missing explicit --outdir "$SCRATCH/res"')
    if 'rm -f {sample}' in fq:
        fail('fastqc: still removes repo-root output names')
    if '[ -s "$SCRATCH/res/$f" ]' not in fq:
        fail('fastqc: missing non-empty validation of scratch outputs')
    for ln in fq.splitlines():
        st = ln.strip()
        if not st.startswith('mv '):
            continue
        toks = shlex.split(st)
        for src in toks[1:-1]:
            if not src.startswith('$SCRATCH/res/'):
                fail('fastqc: mv source is not scratch-staged: ' + st)

    for name in ('fastp', 'fastp_split', 'fastp_umi'):
        body = rules[name]
        for opt in ('--out1', '--out2', '--json', '--html'):
            if opt + ' "$SCRATCH/res/' not in body:
                fail('%s: %s is not directed into scratch: %s' % (name, opt, opt + ' "$SCRATCH/res/'))
        if 'rm -f {sample}' in body:
            fail('%s: still removes repo-root output names' % name)

for name, body in rules.items():
    if '$SCRATCH/res' in body:
        if 'mkdir -p' not in body or '"$SCRATCH/res"' not in body:
            fail('%s: uses $SCRATCH/res without mkdir -p "$SCRATCH/res"' % name)
    for ln in body.splitlines():
        st = ln.strip()
        if st.startswith('#') or not st.startswith('mv '):
            continue
        try:
            toks = shlex.split(st)
        except ValueError as exc:
            fail('%s: cannot parse mv line (%s): %s' % (name, exc, st))
            continue
        if not toks or toks[0] != 'mv' or len(toks) < 3:
            continue
        for src in toks[1:-1]:
            if (src.startswith('$') or src.startswith('/')
                    or src.startswith('{input')):
                continue
            fail('%s: mv relies on a repo-root-relative source: %s' % (name, st))

if errors:
    for e in errors:
        print('FAIL: ' + e)
    sys.exit(1)
print('  staging static checks PASS (%d rules checked)' % len(rules))
