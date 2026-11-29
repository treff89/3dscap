"""Bundle the research outputs into src/evidence/evidence.json (model, outcome summary, compact reference list).
Run after updating research/*.json:  python3 tools/build-evidence.py"""
import json, os
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'research')
model = json.load(open(os.path.join(R, 'recurrence-model.json')))
summ = json.load(open(os.path.join(R, 'outcomes-summary.json')))
refs = {}
def add(r, quotekey='quote'):
    q = r.get(quotekey) or ''
    e = refs.setdefault(r['id'], {k: r.get(k) for k in ('pmid', 'doi', 'first', 'year', 'journal', 'title', 'design', 'n', 'followupYears')})
    e.setdefault('quotes', [])
    if q and q not in e['quotes'] and len(e['quotes']) < 3: e['quotes'].append(q[:400])
for r in json.load(open(os.path.join(R, 'recurrence.json'))):
    add(r)
    for k in ('quotes',):
        for q in (r.get(k) or [])[:2]:
            if isinstance(q, str): add({**r, 'quote': q})
for r in json.load(open(os.path.join(R, 'outcomes.json'))): add(r)
methods = os.path.join(R, 'methods.json')
if os.path.exists(methods):
    for r in json.load(open(methods)):
        if 'id' in r: add(r)
out = {'model': model, 'outcomes': summ, 'refs': refs}
dst = os.path.join(R, '..', 'src', 'evidence', 'evidence.json')
json.dump(out, open(dst, 'w'), separators=(',', ':'))
print('wrote', dst, os.path.getsize(dst), 'bytes;', len(refs), 'references')
