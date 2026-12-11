#!/usr/bin/env python3
"""B+C④：96 对 ipTM vs SFLC 标签对照分析。
ipTM 来源: /tmp/matrix96_run.log（96 对全完成，零失败）
SFLC 标签: b3b_sflc_test.parse_s1()（Table S1 相对荧光强度）
主分析: Spearman 关联（ipTM vs SFLC mean）+ 二分对照（SFLC 高/低组 ipTM 差）
"""
import json, re, os, sys
from collections import defaultdict

HERE = '/Users/jiaogenlin/Projects/ai-half/docs/audit_protocol_paper/opensource_repo'
BOT = '/Users/jiaogenlin/Projects/ai-half/scene_mathematics/extended/computational_botany'
sys.path.insert(0, BOT)

ARFS = ['ARF1', 'ARF4', 'ARF5', 'ARF6', 'ARF9', 'ARF10', 'ARF12', 'ARF18']
IAAS = ['IAA1', 'IAA3', 'IAA6', 'IAA7', 'IAA9', 'IAA12', 'IAA13', 'IAA14', 'IAA17', 'IAA18', 'IAA19', 'IAA28']

# 1) ipTM
iptm = {}
for m in re.finditer(r'DONE (\S+) iptm=([\d.]+)', open('/tmp/matrix96_run.log', encoding='utf-8').read()):
    arf, iaa = m.group(1).split('__')
    iptm[(arf, iaa)] = float(m.group(2))
print(f'ipTM 对数: {len(iptm)}')

# 2) SFLC 标签
sys.path.insert(0, BOT)
import importlib.util
spec = importlib.util.spec_from_file_location('b3b', os.path.join(BOT, 'b3b_sflc_test.py'))
# b3b 在 computational_botany 根，不在子目录
spec = importlib.util.spec_from_file_location('b3b', os.path.join(BOT, 'b3b_sflc_test.py'))
b3b = importlib.util.module_from_spec(spec)
spec.loader.exec_module(b3b)
sflc = b3b.parse_s1()
print(f'SFLC 标签对数: {len(sflc)}')

# 3) 配对关联
n = 0
x_ip, y_sflc, labels = [], [], []
for arf in ARFS:
    for iaa in IAAS:
        key = (arf, iaa)
        if key not in iptm or key not in sflc:
            continue
        x_ip.append(iptm[key])
        y_sflc.append(sflc[key])
        labels.append(key)
        n += 1
print(f'配对完成: {n}')

from scipy.stats import spearmanr, pearsonr
rho, p_s = spearmanr(x_ip, y_sflc)
r_p, p_p = pearsonr(x_ip, y_sflc)
print(f'Spearman ρ={rho:.3f} p={p_s:.4g}')
print(f'Pearson  r={r_p:.3f} p={p_p:.4g}')

# 4) 高/低 SFLC 二分
import statistics
sflc_vals = [sflc[(a,i)] for a in ARFS for i in IAAS if (a,i) in iptm and (a,i) in sflc]
med = statistics.median(sflc_vals)
hi = [iptm[(a,i)] for a in ARFS for i in IAAS if (a,i) in iptm and (a,i) in sflc and sflc[(a,i)] >= med]
lo = [iptm[(a,i)] for a in ARFS for i in IAAS if (a,i) in iptm and (a,i) in sflc and sflc[(a,i)] < med]
print(f'二分: SFLC≥中位 n={len(hi)} ipTM均值={sum(hi)/len(hi):.3f}; SFLC<中位 n={len(lo)} ipTM均值={sum(lo)/len(lo):.3f}')

# 5) 按模型 ipTM 均值概览
by_arf = defaultdict(list)
for arf in ARFS:
    for iaa in IAAS:
        if (arf, iaa) in iptm:
            by_arf[arf].append(iptm[(arf, iaa)])
for arf in ARFS:
    vs = by_arf[arf]
    print(f'  {arf}: n={len(vs)} mean={sum(vs)/len(vs):.3f} range=[{min(vs):.3f},{max(vs):.3f}]')

json.dump({'n_pairs': n, 'spearman_rho': round(rho,3), 'spearman_p': float(p_s),
           'pearson_r': round(r_p,3), 'median_iptm': round(statistics.median(x_ip),3)},
          open(os.path.join(HERE, 'reliability', 'matrix96_vs_sflc.json'), 'w'), indent=1)
print('written: reliability/matrix96_vs_sflc.json')
