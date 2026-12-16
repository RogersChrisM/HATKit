#!/usr/bin/env bash
curl -s "https://www.encodeproject.org/search/?type=Experiment&assay_title=ATAC-seq&internal_tags=ENTEx&status=released&biosample_ontology.classification=tissue&format=json&limit=all" \
| python3 -c "
import json, sys
data = json.load(sys.stdin)
for exp in sorted(data.get('@graph', []), key=lambda x: x.get('biosample_ontology', {}).get('term_name', '')):
    accession = exp.get('accession', '')
    tissue = exp.get('biosample_ontology', {}).get('term_name', '')
    systems = exp.get('biosample_ontology', {}).get('system_slims', [])
    # Skip hematopoietic/immune
    if any(s in {'immune system', 'hematopoietic system'} for s in systems):
        continue
    label = tissue.replace(' ', '_').replace('/', '_')
    print(f'{accession}\t{label}')
" > accessions.txt
