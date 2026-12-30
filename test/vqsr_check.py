#!/usr/bin/env python3
"""Offline checks for the FilterVariantTranches fixture resource override.

Python 3.6-compatible (no tomllib): reads main.oxoflow raw text and the
committed bgzip/tabix fixture resource VCF directly.
"""
import gzip
import os
import re
import sys

errors = []


def fail(msg):
    errors.append(msg)


text = open('main.oxoflow').read()

# Dedicated override keys must default to empty so real-data users keep the
# Broad GRCh38 dbSNP + known_indels + known_snps --resource defaults.
for key in ('vqsr_snp_resources', 'vqsr_snp_resources_tbi',
            'vqsr_indel_resources', 'vqsr_indel_resources_tbi'):
    if not re.search(r'(?m)^%s = \[\]\s*$' % re.escape(key), text):
        fail('config key %s must exist with an empty-list default' % key)

m = re.search(r'(?m)^name = "gatk_filtervarianttranches"\n(.*?)^shell = """\n(.*?)\n"""',
              text, re.S)
if not m:
    fail('could not find gatk_filtervarianttranches rule shell')
else:
    shell = m.group(2)
    required = (
        'set -euo pipefail',
        'VQSR_SNP_RES=$(echo {config.vqsr_snp_resources}',
        'VQSR_INDEL_RES=$(echo {config.vqsr_indel_resources}',
        'VQSR_SNP_TBI=$(echo {config.vqsr_snp_resources_tbi}',
        'VQSR_INDEL_TBI=$(echo {config.vqsr_indel_resources_tbi}',
        'add_vqsr_resource()',
        'for i in "${!VQSR_SNP_ARR[@]}"; do',
        'add_vqsr_resource "${VQSR_SNP_ARR[$i]}" "${VQSR_SNP_TBI_ARR[$i]}" snp',
        'for i in "${!VQSR_INDEL_ARR[@]}"; do',
        'add_vqsr_resource "${VQSR_INDEL_ARR[$i]}" "${VQSR_INDEL_TBI_ARR[$i]}" indel',
        '[ -f "{config.dbsnp}" ]',
        'SITES="--resource $DBSNP"',
        'for v in $(echo {config.known_indels}',
        '[ -f "{config.known_snps}" ]',
        '[ -f "{config.known_snps_tbi}" ]',
        'KNOWN_SNPS="$SCRATCH/res/$(basename "{config.known_snps}")"',
        'SITES="$SITES --resource $KNOWN_SNPS"',
        'FilterVariantTranches --variant {input[0]} $SITES',
        '--output "$SCRATCH/res/{sample}.haplotypecaller.filtered.vcf.gz"',
        'mv "$SCRATCH/res/{sample}.haplotypecaller.filtered.vcf.gz" '
        '"$SCRATCH/res/{sample}.haplotypecaller.filtered.vcf.gz.tbi" '
        '{config.out_dir}/variant_calling/haplotypecaller/{sample}/',
    )
    for req in required:
        if req not in shell:
            fail('FilterVariantTranches shell missing: ' + req)
    for line in shell.splitlines():
        if 'FilterVariantTranches' in line and '|| true' in line:
            fail('FilterVariantTranches failure is masked by || true: ' + line)
        if line.strip().startswith('mv ') and '|| true' in line:
            fail('FilterVariantTranches move is masked by || true: ' + line)

resource = 'test/fixtures/filtervarianttranches_fixture_resources.vcf.gz'
index = resource + '.tbi'
if not os.path.isfile(resource):
    fail('missing fixture resource VCF: ' + resource)
if not os.path.isfile(index):
    fail('missing fixture resource index: ' + index)
else:
    raw = open(index, 'rb').read(4)
    if raw == b'TBI\x01':
        ok = True
    else:
        try:
            ok = gzip.open(index, 'rb').read(4) == b'TBI\x01'
        except Exception:
            ok = False
    if not ok:
        fail('fixture resource .tbi magic is not TBI\\x01 (raw or bgzip): %r' % raw)

expected = [
    ('chr21', '10539176', 'G', 'C'),
    ('chr21', '10542388', 'C', 'G'),
    ('chr21', '15791985', 'T', 'G'),
    ('chr21', '29042315', 'G', 'C'),
    ('chr21', '31946403', 'A', 'T'),
    ('chr21', '32322367', 'C', 'A'),
    ('chr21', '33569432', 'A', 'T'),
    ('chr21', '33819281', 'C', 'G'),
    ('chr21', '36146432', 'G', 'T'),
    ('chr21', '36413035', 'A', 'T'),
    ('chr21', '36896930', 'G', 'T'),
    ('chr21', '37183457', 'A', 'T'),
    ('chr21', '41742283', 'G', 'C'),
    ('chr21', '41746102', 'C', 'A'),
    ('chr21', '41834806', 'C', 'A'),
    ('chr21', '43800538', 'A', 'G'),
    ('chr21', '43802295', 'T', 'G'),
    ('chr21', '44109103', 'A', 'C'),
    ('chr21', '44591896', 'G', 'T'),
    ('chr21', '45175958', 'T', 'C'),
    ('chr21', '46285267', 'A', 'G'),
]
if os.path.isfile(resource):
    header = []
    records = []
    try:
        with gzip.open(resource, 'rt') as f:
            for line in f:
                if line.startswith('#'):
                    header.append(line.rstrip('\n'))
                    continue
                records.append(tuple(line.rstrip('\n').split('\t')))
    except Exception as exc:
        fail('fixture resource VCF is not readable gzip/VCF: %s' % exc)
    if not any(h == '##fileformat=VCFv4.2' for h in header):
        fail('fixture resource lacks ##fileformat=VCFv4.2')
    if '##contig=<ID=chr21,length=46709983>' not in header:
        fail('fixture resource lacks chr21 contig header')
    if not any(h.startswith('#CHROM\tPOS\tID\tREF\tALT') for h in header):
        fail('fixture resource lacks VCF column header')
    got = [(r[0], r[1], r[3], r[4]) for r in records if len(r) >= 5]
    if got != expected:
        fail('fixture resource records differ from expected 21 chr21 SNPs '
             '(got %d records)' % len(got))
    if os.path.getsize(resource) > 10000:
        fail('fixture resource VCF unexpectedly large (>10KB)')

if errors:
    for e in errors:
        print('FAIL: ' + e)
    sys.exit(1)
print('  VQSR fixture resource checks PASS (%d chr21 SNPs, override wiring, strict mode)' % len(expected))
