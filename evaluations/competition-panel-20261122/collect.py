import csv,hashlib,json,statistics
from pathlib import Path
r=Path(__file__).resolve().parent
p=r.parents[1]
def read(x):return json.loads(x.read_text())
def digest(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def write_tsv(path,key,rows):
    with path.open(newline='') as f:
        reader=csv.DictReader(f,delimiter='\t');existing={x[key]:x for x in reader};fields=reader.fieldnames
    for row in rows:existing[row[key]]=row
    temp=path.with_suffix('.tmp')
    with temp.open('w',newline='') as f:
        w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(existing.values())
    temp.replace(path)
table=[];candidates=[];evals=[];metrics=[]
for track in ('TL1A','IL7RA'):
    d=r/track
    ids=read(d/'ids.json')
    sequences=read(d/'inputs/sequences.json')
    target=digest(d/'inputs/target.fasta')
    msa=digest(d/'inputs/target.a3m')
    for sid in ids:
        result=[]
        for seed in (46,47):
            status=d/f'status-{seed}.json'
            f=d/f'seed{seed}'/sid/'result.json'
            if not f.exists():continue
            m=read(f)
            assert m['seed']==seed and m['msa_sha256']==msa and m['samples']==1 and m['templates'] is False
            assert m['loops']==20 and m['sampling_steps']==200 and m['id']==sid
            result.append((seed,m['ipSAE']['10'],m['ipSAE']['15']))
            evals.append(dict(evaluation_id=f'competition-panel-20261122:{sid}:{seed}',candidate_id=sid,sequence_sha256=hashlib.sha256(sequences[sid].encode()).hexdigest(),target_id=track,target_manifest_sha256='NA',evaluator_name='ESMFold2',evaluator_version='local weights-xet calibration snapshot',evaluation_role='proxy_evaluation',evaluation_config_sha256=digest(r/'protocol.json'),seed=seed,status='ok',started_at='NA',finished_at='NA',summary_path=str(f.relative_to(p)),notes=f'target_fasta_sha256={target}; MSA_sha256={msa}; default masking; official equivalence unverified'))
        metrics.append(dict(track=track,id=sid,scores=result))
        values=[x[1] for x in result]
        table.append(f"| {track} | {sid} | "+' / '.join(f'{x:.3f}' for x in values)+f" | {min(values):.3f} |" if values else f"| {track} | {sid} | 待完成 | — |")
        seq=sequences[sid]
        origin={'shared_face_03':'interface-consensus-20261122','d20_v12_02':'interface-consensus-v12-20261118','d20_v12_07':'interface-consensus-v12-20261118','alt80_design_3_0':'diversity-v13-20261118'}[sid]
        candidates.append(dict(candidate_id=sid,target_id=track,molecule_type='minibinder',sequence=seq,length_aa=len(seq),sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),first_generated_at='NA',origin_run_id=origin,parent_candidate_id='NA',target_manifest_sha256='NA',generation_method='see origin run',generation_config_sha256='NA',status='shortlisted'))
extra=r/'IL7RA/local-iteration/default-recheck'
if (extra/'inputs/sequences.json').exists():
    sid='OF3_seed43_01'
    seq=read(extra/'inputs/sequences.json')[sid]
    h=hashlib.sha256(seq.encode()).hexdigest()
    candidates.append(dict(candidate_id=sid,target_id='IL7RA',molecule_type='minibinder',sequence=seq,length_aa=len(seq),sequence_sha256=h,first_generated_at='NA',origin_run_id='shared-face03-solublempnn-20261122',parent_candidate_id='shared_face_03',target_manifest_sha256='NA',generation_method='SolubleMPNN',generation_config_sha256='NA',status='generated'))
    for seed in (46,47):
        ff=extra/f'seed{seed}'/sid/'result.json'
        if not ff.exists():continue
        mm=read(ff);assert mm['seed']==seed and mm['id']==sid
        evals.append(dict(evaluation_id=f'competition-panel-20261122:{sid}:{seed}',candidate_id=sid,sequence_sha256=h,target_id='IL7RA',target_manifest_sha256='NA',evaluator_name='ESMFold2',evaluator_version='local weights-xet calibration snapshot',evaluation_role='proxy_evaluation',evaluation_config_sha256=digest(r/'protocol.json'),seed=seed,status='ok',started_at='NA',finished_at='NA',summary_path=str(ff.relative_to(p)),notes='selected by local repack; default masking; official equivalence unverified'))
write_tsv(p/'registry/candidates.tsv','candidate_id',candidates)
write_tsv(p/'registry/evaluations.tsv','evaluation_id',evals)
(r/'panel-summary.json').write_text(json.dumps(metrics,indent=2))
novpath=r/'IL7RA/sequence-screen/novelty-summary.json'
nov=read(novpath) if novpath.exists() else None
chars=read(p/'submissions/IL7RA/20261122_v01/manifest.json')['summary_chars']
hist=p/'runs/TL1A/esmfold2-alt80-review-20261121/REPORT.md'
il_hist=p/'runs/IL7RA/shared-face03-seed-audit-20261122/REPORT.md'
done=sum(len(x['scores']) for x in metrics)
table='\n'.join(table)
report=f'''# 长江杯候选默认 ESMFold2 复评

IL-7Rα 独立草稿位于 submissions/IL7RA/20261122_v01，仅含 shared_face_03，80 aa，name,sequence，摘要 {chars} 字符，通过本地校验。TL1A v03 草稿保留。两赛道均未上传或提交。

同一组固定默认种子 46、47（IL-7Rα 是已测试种子的复跑），各 1 样本、无模板、仅靶点 MSA，20 loops、200 步。IL-7Rα 使用 219 aa/535 行，TL1A 使用 180 aa ×3/1024 行。保留 TL1A 低分对照 v20_p74N 和 IL-7Rα 历史 design_1_1、interface_03，本批未重算它们。官方确切权重、种子及 ipSAE 口径未验证。完成 {done}/8。

| 赛道 | 候选 | ipSAE10（种子 46 / 47） | 最低值 |
|---|---|---:|---:|
{table}

C 端 His 标签复核采用 Asp239 Cα 附近几何距离。7 份结构距离 binder 为 50.65–62.67 Å，28 Å 的直接 His6 可及范围粗筛无命中；实际连接肽未知。重读 4 份 OF3 N182 NAG 二糖构象，复得 14.02–18.90 Å 的最近距离，所测构象未见严重跨链重叠。具体糖型、占据率和长糖链仍待确认。

新颖性结果：{json.dumps(nov,ensure_ascii=False)}。该筛查覆盖本地冻结 PDB、Swiss-Prot 与 305 条 IL-7Rα 补充专利记录，官方数据库未获得。

亲本、原主备与替代表位均保留。结果以固定默认设置及既有 AF2/OF3 证据评估，特别比较低分尾部。选取的遮蔽图案独立归档，不用于排名。历史复评：{hist.relative_to(p)} 与 {il_hist.relative_to(p)}。
'''
(r/'REPORT.md').write_text(report,encoding='utf-8')
if done==8:
    ranks=[]
    for x in metrics:
        values=[v[1] for v in x['scores']]
        ranks.append(dict(track=x['track'],id=x['id'],median=statistics.median(values),worst=min(values)))
    ranks.sort(key=lambda x:(x['track'],-x['worst'],-x['median']))
    (r/'priority.json').write_text(json.dumps(ranks,indent=2))
    with (r/'REPORT.md').open('a',encoding='utf-8') as f:
        f.write('\n默认复评优先级（赛道内按最低值再按中位数排序）见 priority.json。IL-7Rα 草稿为暂定主选，保留用于后续默认验证；TL1A 原草稿和对照保留。\n')
extra_selection=r/'IL7RA/local-iteration/selection.json'
if extra_selection.exists():
    follow=[]
    for seed in (46,47):
        q=r/'IL7RA/local-iteration/default-recheck'/f'seed{seed}'/'OF3_seed43_01/result.json'
        if q.exists():follow.append((seed,read(q)['ipSAE']['10']))
    with (r/'REPORT.md').open('a',encoding='utf-8') as f:
        f.write('\n补充迭代：7 条历史 SolubleMPNN 变体按各自同进程亲本的局部重排结果作对照，OF3_seed43_01 的界面能量变化 -3.81 REU、未满足位点减少 1，7 个局部相容糖链探针均未撞 binder。默认 ESMFold2 进度与分数：'+str(follow)+'。该变体不在提交草稿中。\n')
g=r/'TL1A/alt80-N133/summary.json'
if g.exists():
    with (r/'REPORT.md').open('a',encoding='utf-8') as f:
        f.write('\nalt80 的新种子 N133 显式嫁接：'+json.dumps(read(g),ensure_ascii=False)+'。相容构象证明空间可容纳性，实际糖型及亲和力未知。\n')
print(report)
