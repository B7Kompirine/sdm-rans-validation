"""SDM vaka katsayıları: sonuc/<vaka>/postProcessing/{kuvvet,kuvvetGovde}/<başlangıç>/force.dat ve moment.dat'tan gövde
ekseni katsayıları; son N iterasyonun ortalaması ve yarı aralığı (yakınsama), TM-86717 Tablo 2'nin aynı (α, β) satırıyla
yan yana. Eksen x arkaya, y sağa, z yukarı; TM-86717 işaretleri: CN = Fz/qS, CA = Fx/qS, CY = Fy/qS, Cl = -Mx/qSb,
Cm = My/qSc, Cn = -Mz/qSb. forces mutlak basıncı integraller: yama başına p∞ payı (Σ p∞ Sf, kos.sh başlangıçta ölçer:
postProcessing/{govde,taban}) kuvvetlerden çıkarılır. Kapalı modelde gövde + taban payı sıfır; sting'li modelde sting
kesiti kadar. "taban p∞" sütunu yalnız gövde yaması (taban basıncı p∞ sayılır). Pay eksen üzerinde etkidiğinden momentler
değişmez. Yarım modelde (vaka adında yarim) boyuna kuvvet ve moment iki katı, yanal katsayılar simetriden sıfır (boş).
Özet sonuc/<vaka>/katsayi.txt'ye de yazılır. Kullanım: python -I katsayi.py <vaka> [N]"""
import csv
import glob
import os
import re
import sys

import numpy as np

sys.stdout.reconfigure(encoding='utf-8')
BURADA = os.path.dirname(os.path.abspath(__file__))
S, B, C = 0.1238 * 0.375 ** 2, 0.2286, 0.0862   # SDM-S: RTO-TR-26 kanat alanı ölçekli, açıklık ve MAC (TM-86717)
BELIRSIZ = {'CA': 0.01, 'CN': 0.01, 'CY': 0.005, 'Cl': 0.0005, 'Cm': 0.01, 'Cn': 0.0005}   # TM-86717 2.5.3, okuma (s. 6 görüntüsü)
oku = lambda yol: open(yol, encoding='utf-8').read()
Q = float(re.search(r'qInf\s+(\S+);', oku(os.path.join(BURADA, 'sablon', 'system', 'akis'))).group(1))
vaka, N = os.path.join(BURADA, 'sonuc', sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 500
YARIM = 'yarim' in sys.argv[1]


def p_payi(yama):
    """Yamanın Σ p∞ Sf vektörü: basincIntegral'in 0 anı satırındaki basınç kuvveti (klasör adı vakanın son zamanı olabilir)."""
    satir = oku(glob.glob(os.path.join(vaka, 'postProcessing', yama, '*', 'force.dat'))[0]).splitlines()
    baslik = [s for s in satir if s.startswith('#')][-1].lstrip('#').split()
    veri = next(s.split() for s in satir if s.strip() and not s.startswith('#') and float(s.split()[0]) == 0)
    i = baslik.index('pressure_x')
    return np.array(veri[i:i + 3], float)


def seri(fo, ad):
    """İterasyon ve toplam (x, y, z). Yeniden başlayan koşu aynı klasöre <ad>_0.dat... yazar: bütün dosyalar yazılma
    sırasıyla birleştirilir, örtüşen iterasyonda en son koşu kalır."""
    parca = []
    for yol in sorted(glob.glob(os.path.join(vaka, 'postProcessing', fo, '*', ad + '*.dat')), key=os.path.getmtime):
        satir = oku(yol).splitlines()
        baslik = [s for s in satir if s.startswith('#')][-1].lstrip('#').replace('(', ' ').replace(')', ' ').split()
        veri = np.array([[float(t) for t in s.replace('(', ' ').replace(')', ' ').split()]
                         for s in satir if s.strip() and not s.startswith('#')])
        i = baslik.index('total_x')
        parca.append(veri[:, [0, i, i + 1, i + 2]])
    v = np.concatenate(parca)[::-1]   # ters sırada np.unique ilk görüleni, yani en son yazılanı tutar
    return v[np.unique(v[:, 0], return_index=True)[1]]


def katsayilar(fo, f0):
    F, M = seri(fo, 'force'), seri(fo, 'moment')
    F[:, 1:] -= f0
    if YARIM:
        F[:, 1:] *= 2
        M[:, 1:] *= 2
    k = {'CN': F[:, 3] / (Q * S), 'CA': F[:, 1] / (Q * S), 'CY': F[:, 2] / (Q * S),
         'Cm': M[:, 2] / (Q * S * C), 'Cn': -M[:, 3] / (Q * S * B), 'Cl': -M[:, 1] / (Q * S * B)}
    if YARIM:
        k.update({a: np.full(len(F), np.nan) for a in ('CY', 'Cn', 'Cl')})
    return F[:, 0], k


yon = oku(os.path.join(vaka, 'yon'))
alfa, beta = (float(re.search(rf'{a}\s+(\S+);', yon).group(1)) for a in ('alfa', 'beta'))
tablo = [r for r in csv.DictReader(open(os.path.join(BURADA, '..', '..', 'veri', 'sdm', 'tm86717_tablo2.csv')))
         if abs(float(r['alfa']) - alfa) < 0.3 and abs(float(r['beta']) - beta) < 0.3]
it, tum = katsayilar('kuvvet', p_payi('govde') + p_payi('taban'))
_, govde = katsayilar('kuvvetGovde', p_payi('govde'))
son = it > it[-1] - N
satir = [f'{os.path.basename(vaka)}: α {alfa:g}°, β {beta:g}°; {int(it[-1])} iterasyon, son {son.sum()} iterasyon ortalaması',
         f'{"":4s} {"CFD":>9s} {"±yarı aralık":>13s} {"taban p∞":>9s} {"TM-86717":>9s} {"fark":>8s} {"tünel ±":>8s}']
for ad in ('CN', 'CA', 'Cm', 'CY', 'Cn', 'Cl'):
    x, g = tum[ad][son], govde[ad][son]
    ref = float(tablo[0][ad]) if tablo else float('nan')
    satir.append(f'{ad:4s} {x.mean():9.4f} {np.ptp(x) / 2:13.4f} {g.mean():9.4f} {ref:9.4f} {x.mean() - ref:+8.4f} '
                 f'{BELIRSIZ.get(ad, float("nan")):8.4f}')
print('\n'.join(satir))
open(os.path.join(vaka, 'katsayi.txt'), 'w', encoding='utf-8', newline='\n').write('\n'.join(satir) + '\n')
