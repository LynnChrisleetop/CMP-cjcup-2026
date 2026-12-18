import argparse, collections, csv, hashlib, importlib.util, io, json, statistics, subprocess, urllib.parse, urllib.request, zipfile
from pathlib import Path

here = Path(__file__).resolve().parent
root = here.parents[2]
base = root / 'evaluations/two-track-calibration-20261125/novelty'
spec = importlib.util.spec_from_file_location('preflight', base/'preflight_candidates.py')
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
parser = argparse.ArgumentParser()
parser.add_argument('--track', choices=['TL1A','IL7RA'])
parser.add_argument('--candidate-input', type=Path)
parser.add_argument('--output', type=Path)
args = parser.parse_args()
if args.candidate_input and not (args.track and args.output):
    parser.error('--candidate-input requires --track and --output')
if args.output and args.output.exists():
    parser.error('output already exists')

def write(path, data):
    with path.open('x') as f:
        json.dump(data, f, indent=2)
        f.write('\n')

def get(name, url):
    dest = here/name
    if not dest.exists():
        raw = urllib.request.urlopen(url, timeout=35).read()
        with dest.open('xb') as f:
            f.write(raw)
    return dest.read_bytes()

q = urllib.parse.urlencode(dict(dataset='Anthropic/claude-protein-binder-design',config='design_summary',split='full',
                               where='"target"=\'IL-7Ra\'',offset=0,length=100))
urls = {
    'anthropic-il7ra-design-summary.json':'https://datasets-server.huggingface.co/filter?'+q,
    'pxdesign-designed-binders.zip':'https://protenix.github.io/pxdesign/assets/designed_binders.csv.zip',
}
a,p = (get(name, url) for name,url in urls.items())
h = json.loads(a)
arows = [x['row'] for x in h['rows']]
assert len(arows) == h['num_rows_total'] == 90 and all(x['target']=='IL-7Ra' for x in arows)
with zipfile.ZipFile(io.BytesIO(p)) as z:
    prows = [x for x in csv.DictReader(io.StringIO(z.read('designed_binders.csv').decode('utf-8-sig')))
             if x['target'].lower().replace('-','')=='il7ra']
assert len(prows)==10
extra = {'Anthropic_IL7RA_experimental_positive': [(x['uuid'],x['sequence'],True) for x in arows if x['binder_final'] is True],
         'PXDesign_IL7RA_labels_unavailable':[(x['name'],x['sequence'],False) for x in prows]}
assert len(extra['Anthropic_IL7RA_experimental_positive']) == 49
aligners = m.models()
manifest = {'rules_url':'https://aiprotein.sjtu.edu.cn/',
            'augmentation':{name:dict(url=url,sha256=m.sha256(here/name)) for name,url in urls.items()},
            'pinned_baseline_manifest_sha256':m.sha256(base/'novelty-audit.json'),
            'limitations':{'TL1A':'Pinned patent mixed extractions and broad databases; no comprehensively verified same-target positive library.',
                           'IL7RA':'No verified per-sequence positive assets for Protein CREATE, TorchCraft or OpenAI report in this audit.',
                           'official':'Official database/alignment unverified; report is local only.'}}
for track in ([args.track] if args.track else ['TL1A','IL7RA']):
    retained_dir = root/'submissions'/track/'20261125_v09'
    subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS'],cwd=retained_dir,check=True)
    retained = retained_dir/'sequences.csv'
    input_path = args.candidate_input or retained
    queries = m.load_queries(argparse.Namespace(input=input_path,format='auto',id_column='name',sequence_column='sequence'))
    baseline = m.table(retained,('name','sequence'),',')
    pinned = json.loads((base/'novelty-audit.json').read_text())['source_fasta_sha256']
    bh,bc,be = m.compare_broad(queries,pinned)
    th,tc,te,pos,review,strong = m.compare_targeted(track,queries,pinned)
    rows = []
    for name,query in queries:
        internal = []
        for rid,seq in baseline + [q for q in queries if q not in baseline]:
            if input_path == retained and rid == name: continue
            if rid == name and seq == query and (rid, seq) not in baseline: continue
            n = m.exact_overlap(query,seq) or m.exact_overlap(seq,query)
            if n: internal.append(m.exact_evidence(query,seq,rid,'draft_or_batch',n))
        facts = {}
        for label, refs in (extra.items() if track=='IL7RA' else []):
            matches, exact, best = [], [], None
            for rid,seq,positive in refs:
                if n := m.exact_overlap(query,seq): exact.append(m.exact_evidence(query,seq,rid,label,n))
                for mode,al in aligners.items():
                    hit = m.align_result(query,seq,al)
                    if not hit or max(hit['reference_coverage'],hit['query_coverage'])<.8: continue
                    hit.update(reference=rid,alignment_mode=mode,known_same_target=positive)
                    if best is None or hit['identity']>best['identity']: best=hit
                    if 10*hit['matches']>7*hit['alignment_columns']: matches.append(hit)
            facts[label]=dict(n=len(refs),exact=exact,above70_and_cov80=matches,strongest=best)
        confirmed_hits = any(v['exact'] or any(x['known_same_target'] for x in v['above70_and_cov80']) for v in facts.values())
        other_hits = any(v['above70_and_cov80'] for v in facts.values())
        conflict = bool(internal or be[name] or te[name] or pos[name] or confirmed_hits or
                        (args.candidate_input and name in {x[0] for x in baseline}))
        decision = 'conflict_review' if conflict else 'reference_identity_review' if (review[name] or other_hits) else 'no_conflict_with_available_local_refs'
        rows.append(dict(candidate=name,sequence_sha256=hashlib.sha256(query.encode()).hexdigest(),length=len(query),
                         decision=decision,draft_or_batch_exact=internal,broad_exact=be[name],targeted_exact=te[name],
                         known_70_80=pos[name],other_70_80_review=review[name],strongest_covered_targeted=strong[name],added_references=facts))
    out=args.output or here/f'v09-{track}-novelty.json'
    write(out,dict(manifest,track=track,input_sha256=m.sha256(input_path),draft_sha256=m.sha256(retained),
                   reference_sha256=dict(bh,**th),reference_counts=dict(bc,**tc),candidates=rows,
                   official_novelty='unverified',uploaded=False,submitted=False))
    print(track, len(rows), dict(collections.Counter(x['decision'] for x in rows)), out)
