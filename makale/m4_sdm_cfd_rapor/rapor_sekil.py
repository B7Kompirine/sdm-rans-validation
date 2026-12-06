"""SDM CFD ara raporunun şekilleri ve tabloları. Girdiler: cfd/sdm/sonuc/ozet.csv (katsayi.py, son 500 iterasyon ortalaması),
veri/sdm/tm86717_tablo2.csv, veri/sdm/rto_tr26_s381.csv (β 0), Cm teşhis sentezindeki tünel ve literatür okumaları, yüzey
dökümü (cfd/sdm/yuzey_ciz.py; onun ust.png çıktısı da yenilenir) ve geometri (sablon STL). Çıktı: fig/*.pdf, tablo/*.tex.
Kullanım: python -I rapor_sekil.py"""
import contextlib
import csv
import io
import math
import os
import runpy
import statistics as st
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import TwoSlopeNorm

sys.stdout.reconfigure(encoding='utf-8')
BURADA = os.path.dirname(os.path.abspath(__file__))
KOK = os.path.normpath(os.path.join(BURADA, '..', '..'))
SDM = os.path.join(KOK, 'cfd', 'sdm')
EN = os.environ.get('RAPOR_DIL') == 'en'   # İngilizce makale şekilleri: fig_en/, tablolar yazılmaz
FIG, TAB = os.path.join(BURADA, 'fig_en' if EN else 'fig'), os.path.join(BURADA, 'tablo')
os.makedirs(FIG, exist_ok=True)
os.makedirs(TAB, exist_ok=True)

SIYAH, GRI, ACIK = '#0b0b0b', '#52514e', '#9a9893'
# Renk ağ ailesini izler (doğrulanmış kategorik sıra); dolu işaret sting'li, boş işaret sting'siz koşu
AG = {'v1 kaba': ('#2a78d6', 'o'), 'v1 orta': ('#eb6834', 's'), 'v2 kaba': ('#1baf7a', 'D'), 'v2 orta': ('#eda100', '^'),
      'v2 ince': ('#8a3ffc', 'v')}
SERI = [('v1 kaba', False, 'kaba_a'), ('v1 kaba', True, 'kaba_sting_a'), ('v1 orta', False, 'orta_a'),
        ('v2 kaba', False, 'kaba_v2_yarim_a'), ('v2 kaba', True, 'kaba_v2_yarim_sting_a'), ('v2 orta', True, 'orta_v2_yarim_sting_a'),
        ('v2 ince', True, 'ince_v2_yarim_sting_a')]
HUCRE = {'kaba': 785318, 'orta': 1759105, 'kaba_sting': 933220, 'kaba_v2_yarim': 1365531,
         'kaba_v2_yarim_sting': 1499231, 'orta_v2_yarim_sting': 3192200, 'ince_v2_yarim_sting': 6453210}

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.edgecolor': ACIK, 'axes.linewidth': 0.6,
                     'axes.labelcolor': SIYAH, 'xtick.color': GRI, 'ytick.color': GRI, 'axes.grid': True,
                     'grid.color': '#e4e3df', 'grid.linewidth': 0.5, 'legend.frameon': False, 'legend.fontsize': 8,
                     'pdf.fonttype': 42})


def oku(yol):
    return list(csv.DictReader(open(yol, encoding='utf-8')))


ozet = {r['vaka']: r for r in oku(os.path.join(SDM, 'sonuc', 'ozet.csv'))}
tm = [r for r in oku(os.path.join(KOK, 'veri', 'sdm', 'tm86717_tablo2.csv')) if float(r['beta']) == 0 and float(r['alfa']) <= 16]
rto = oku(os.path.join(KOK, 'veri', 'sdm', 'rto_tr26_s381.csv'))


def ad(aile, sting):
    return f"{aile} {'sting' + chr(39) + 'li' if sting else '(sting' + chr(39) + 'siz)'}"


def noktalar(onek, k):
    """Serinin β 0, SST vakaları, α sırasıyla: (α, değer, yarı aralık)."""
    return sorted((float(r['alfa']), float(r[k]), float(r[k + '_yari'])) for v, r in ozet.items()
                  if v.startswith(onek) and v.endswith('_b0') and r['model'] == 'kOmegaSST'
                  and v[len(onek):-3].replace('.', '').isdigit())


def isaret(aile, sting):
    renk, m = AG[aile]
    return dict(color=renk, marker=m, mfc=renk if sting else 'white', mec=renk, mew=1.4)


CEVIRI = [('Tüneller (7 veri seti, 5 tesis)', 'Wind tunnels (7 data sets, 5 facilities)'),
          ('Ortalamaya katılmayan tüneller', 'Tunnels excluded from the mean'), ('Başka CFD çalışmaları', 'Other CFD studies'),
          ('Bu çalışma: ', 'This work: '), ('Bu çalışma', 'This work'), ('tünel ortalaması', 'tunnel mean'),
          ('standart sapma', 'standard deviation'), ('Tünel: NRC, iki yayımdaki kopyanın ortalaması', 'Tunnel: NRC, mean of two published copies'),
          ('Tünel: ', 'Tunnel: '), ('Başka CFD: ', 'Other CFD: '), ('laminer', 'laminar'), ('Hücum açısı', 'Angle of attack'),
          ('Normal kuvvet katsayısı', 'Normal-force coefficient'), ('Yunuslama momenti katsayısı', 'Pitching-moment coefficient'),
          ("sting'li", 'with sting'), ("(sting'siz)", '(no sting)'), ('kaba', 'coarse'), ('orta', 'medium'), ('ince', 'fine'),
          ('Mach ve Re bilinmiyor', 'Mach and Re unknown'), ('su tüneli', 'water tunnel'), ('katkısı', 'contribution'),
          ('kanat + LEX', 'wing + LEX'), ('yatay kuyruk', 'horizontal tail'), ('gövde, moment merkezinin önü', 'fuselage ahead of moment ref.'),
          ('gövde arkası + dikey kuyruk', 'aft fuselage + fin'), ('toplam', 'total'), ('mavi: emme, kırmızı: basınç', 'blue: suction, red: pressure'),
          ('burun ucundan arkaya', 'aft from nose apex'), ('LEX (kanat kökü uzantısı)', 'LEX'), ('kanat', 'wing'),
          ("sting (CFD'deki destek)", 'sting (CFD support)'), ('moment merkezi', 'moment reference'), ('%35 MAC', '35% MAC'), ('kanopi', 'canopy'),
          ('dikey kuyruk', 'fin'), ('hava girişi', 'inlet'), (', β 5°', ', β = 5°'), (', β 0', ', β = 0')]


def kaydet(f, dosya):
    if EN:
        from matplotlib.text import Text

        def cevir(y):
            for a, b in CEVIRI:
                y = y.replace(a, b)
            return y
        f.canvas.draw()   # eksen yazıları çizimde üretilir
        for ax in f.axes:
            if ax.get_yticklabels() and any(t.get_text() and not t.get_text().replace('.', '').replace('−', '').isdigit()
                                            for t in ax.get_yticklabels()):
                ax.set_yticks(ax.get_yticks(), [cevir(t.get_text()) for t in ax.get_yticklabels()])
        for m in f.findobj(Text):
            m.set_text(cevir(m.get_text()))
    f.savefig(os.path.join(FIG, dosya), bbox_inches='tight', pad_inches=0.02)
    plt.close(f)


# 1. Geometri: üstten ve yandan, bölge adlarıyla
def stl_oku(yol):
    bolge, b = {}, None
    for satir in open(yol):
        s = satir.split()
        if s and s[0] == 'solid':
            b = s[1]
            bolge.setdefault(b, [])
        elif s and s[0] == 'vertex':
            bolge[b].append((float(s[1]), float(s[2]), float(s[3])))
    return {k: np.array(v).reshape(-1, 3, 3) for k, v in bolge.items() if v}


geo = stl_oku(os.path.join(SDM, 'sablon', 'constant', 'triSurface', 'sdm_s_v2_sting.stl'))
X0 = 0.206617
renk_geo = {'govde': '#c9c8c3', 'kanat': '#9ec5f4', 'taban': '#c9c8c3', 'sting': '#6f6e69'}
f, (a1, a2) = plt.subplots(2, 1, figsize=(6.3, 4.6), gridspec_kw={'height_ratios': [1.55, 1]})
for ax, (i, j) in ((a1, (0, 1)), (a2, (0, 2))):
    for b in ('sting', 'govde', 'taban', 'kanat'):
        if b in geo:
            ax.add_collection(PolyCollection(geo[b][:, :, [i, j]], facecolors=renk_geo[b], edgecolors='none', rasterized=True))
    ax.axvline(X0, color=SIYAH, lw=0.8, ls=(0, (4, 2)))
    ax.set_aspect('equal')
    ax.grid(False)
    ax.set_xlim(-0.01, 0.62)
a1.set_ylim(-0.125, 0.125)
a2.set_ylim(-0.05, 0.085)
a1.set_ylabel('y (m)')
a2.set_ylabel('z (m)')
a2.set_xlabel('x (m), burun ucundan arkaya')
etiket = dict(fontsize=8, color=SIYAH, arrowprops=dict(arrowstyle='-', color=GRI, lw=0.6))
a1.annotate('LEX (kanat kökü uzantısı)', xy=(0.12, 0.035), xytext=(0.0, 0.095), **etiket)
a1.annotate('kanat', xy=(0.235, 0.085), xytext=(0.275, 0.105), **etiket)
a1.annotate('yatay kuyruk', xy=(0.33, 0.06), xytext=(0.40, 0.095), **etiket)
a1.annotate('sting (CFD\'deki destek)', xy=(0.45, 0.0), xytext=(0.45, 0.06), **etiket)
a1.annotate('moment merkezi\n(%35 MAC, x = 0.2066 m)', xy=(X0, -0.09), xytext=(0.25, -0.118), **etiket)
a2.annotate('kanopi', xy=(0.075, 0.032), xytext=(0.03, 0.07), **etiket)
a2.annotate('dikey kuyruk', xy=(0.32, 0.06), xytext=(0.40, 0.07), **etiket)
a2.annotate('hava girişi', xy=(0.13, -0.03), xytext=(0.03, -0.045), **etiket)
kaydet(f, 'geometri.pdf')


# 2-3. CN(α) ve Cm(α)
def ciz_seriler(ax, k):
    for aile, sting, onek in SERI:
        n = noktalar(onek, k)
        if n:
            ax.errorbar([a for a, _, _ in n], [v for _, v, _ in n], yerr=[e for _, _, e in n], ms=6.5, lw=1.6 if len(n) > 1 else 0,
                        capsize=2, label=f'Bu çalışma: {ad(aile, sting)}', **isaret(aile, sting))


def alfa_sekli(k, dosya, ylab):
    f, ax = plt.subplots(figsize=(6.3, 3.4))
    ta = [float(r['alfa']) for r in tm]
    ax.plot(ta, [float(r[k]) for r in tm], color=SIYAH, marker='s', ms=5, lw=1.2, label='Tünel: TM-86717 (NASA Ames, M 0.6)')
    if k == 'Cm':
        p = sorted((float(r['x']), float(r['deger'])) for r in rto if r['katsayi'] == 'Cm' and r['seri'] == '0' and float(r['x']) <= 16)
        ax.plot([a for a, _ in p], [b for _, b in p], ls='none', marker='^', ms=5.5, mfc='white', mec=SIYAH, mew=1.0,
                label='Tünel: NRC, RTO-TR-26 (M 0.29)')
        ax.plot([0, 5, 10], [-0.0113, 0.0212, 0.0462], color=ACIK, ls=(0, (4, 2)), lw=1.2, marker='o', ms=3.5,
                label='Başka CFD: Fitzgerald et al. (laminer)')
        ax.axhline(0, color=ACIK, lw=0.6)
    else:   # NRC 100 m/s'nin iki bağımsız kopyası (Fitzgerald et al. Şk.4 ve Schmidt & Newman Şk.2a) ortalaması
        ax.plot([0, 5, 10], [-0.0005, 0.366, 0.6575], ls='none', marker='^', ms=5.5, mfc='white', mec=SIYAH, mew=1.0,
                label='Tünel: NRC, iki yayımdaki kopyanın ortalaması (M 0.29)')
    ciz_seriler(ax, k)
    ax.set_xlabel('Hücum açısı α (°)')
    ax.set_ylabel(ylab)
    ax.set_xlim(-1, 16)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=2, handlelength=2.4)
    kaydet(f, dosya)


alfa_sekli('CN', 'cn_alfa.pdf', 'Normal kuvvet katsayısı $C_N$')
alfa_sekli('Cm', 'cm_alfa.pdf', 'Yunuslama momenti katsayısı $C_m$')

# 4. α 5°'te dağılım: 7 tünel veri seti (kopyalar ortalanmış, sentez_hesap.py), dışarıda tutulanlar, başka CFD, bu çalışma
TUNEL5 = {'TM-86717 (NASA Ames)': [-0.0130], 'NRC 100 m/s': [-0.0142, -0.0155, -0.0151], 'NRC 69 m/s': [-0.0156, -0.0187],
          'NAE (NRC)': [-0.0089], 'Torino (TPI)': [-0.0064, -0.0068, -0.0059], 'Ankara (AWT)': [-0.0184], 'FFA': [-0.0095]}
DISARIDA = {'DLR (Mach ve Re bilinmiyor)': 0.0151, 'DSTO su tüneli (Re 8 600)': 0.039}
LITCFD = {'Fitzgerald et al., laminer, β 0': 0.0212, 'Ghoreyshi et al., SST, β 5°': 0.0213,
          'Ghoreyshi et al., SARC, β 5°': 0.0209, 'Ghoreyshi et al., SA, β 5°': 0.0203}
t5 = [st.mean(v) for v in TUNEL5.values()]
T5_ORT, T5_SIG = st.mean(t5), st.stdev(t5)
gruplar = [('Tüneller (7 veri seti, 5 tesis)', [(a, st.mean(v), 'tunel') for a, v in TUNEL5.items()]),
           ('Ortalamaya katılmayan tüneller', [(a, v, 'disarida') for a, v in DISARIDA.items()]),
           ('Başka CFD çalışmaları', [(a, v, 'lit') for a, v in LITCFD.items()]),
           ('Bu çalışma', [(ad(aile, sting), float(ozet[f'{onek}5_b0']['Cm']), (aile, sting)) for aile, sting, onek in SERI
                           if f'{onek}5_b0' in ozet])]
satir = [s for _, g in gruplar for s in g]
f, ax = plt.subplots(figsize=(6.3, 0.22 * len(satir) + 0.9))
ax.axvspan(T5_ORT - T5_SIG, T5_ORT + T5_SIG, color='#efeeea', lw=0)
ax.axvline(T5_ORT, color=GRI, lw=0.8)
for i, (_, v, tur) in enumerate(satir):
    if tur == 'tunel':
        ax.plot(v, i, 's', color=SIYAH, ms=5)
    elif tur == 'disarida':
        ax.plot(v, i, 's', mfc='white', mec=SIYAH, ms=5)
    elif tur == 'lit':
        ax.plot(v, i, 'o', color=ACIK, ms=5.5)
    else:
        ax.plot(v, i, ls='none', ms=7, **isaret(*tur))
ax.set_yticks(range(len(satir)), [s[0] for s in satir], fontsize=8)
ax.set_ylim(len(satir) - 0.4, -1.6)
ax.grid(axis='y', visible=False)
ax.text(T5_ORT + T5_SIG + 0.0008, -1.0, f'tünel ortalaması {T5_ORT:+.4f}, standart sapma {T5_SIG:.4f}', fontsize=8,
        color=GRI, va='center')
y0 = 0
for baslik, g in gruplar:
    ax.axhline(y0 - 0.5, color='#d6d5d0', lw=0.6)
    sag = baslik != 'Bu çalışma'   # bu çalışmanın satırlarında veri sağda: başlık sola
    ax.text(0.0505 if sag else 0.0005, y0 - 0.15, baslik, fontsize=8, color=GRI, ha='right' if sag else 'left', va='top')
    y0 += len(g)
ax.set_xlabel('$C_m$, α = 5°')
ax.set_xlim(-0.03, 0.052)
kaydet(f, 'dagilim_a5.pdf')

# 5-6. Bileşen dökümü ve yüzey basıncı (yuzey_ciz.py; son iterasyonun anlık yüzeyi)
BOLGE = [('kanat + LEX', ['kanat+LEX']), ('yatay kuyruk', ['yatay kuyruk']), ('gövde, moment merkezinin önü', ['gövde, moment merkezi önü']),
         ('gövde arkası + dikey kuyruk', ['gövde, moment merkezi arkası', 'dikey kuyruk']), ('toplam', ['toplam'])]


def yuzey(vaka):
    eski = sys.argv
    sys.argv = ['yuzey_ciz.py', vaka]
    try:
        with contextlib.redirect_stdout(io.TextIOWrapper(io.BytesIO(), encoding='utf-8')):   # yuzey_ciz stdout'u yeniden yapılandırıyor
            g = runpy.run_path(os.path.join(SDM, 'yuzey_ciz.py'), run_name='__main__')
    finally:
        sys.argv = eski
    sonuc = {}
    for b, anahtar in BOLGE:
        mk = np.any([m for k, m in g['bolge'].items() if any(k.startswith(a) for a in anahtar)], axis=0)
        sonuc[b] = (g['F'][mk, 2].sum() / (g['Q'] * g['S']), g['My'][mk].sum() / (g['Q'] * g['S'] * g['C']))
    return sonuc, g


dokum = {}
for aile, sting, onek in SERI:
    v = f'{onek}5_b0'
    if os.path.isfile(os.path.join(SDM, 'sonuc', v, 'yuzey', 'govde.vtk')):
        dokum[ad(aile, sting)] = (yuzey(v), AG[aile][0])
f, (a1, a2) = plt.subplots(1, 2, figsize=(6.3, 2.9), sharey=True)
y = np.arange(len(BOLGE))
h = 0.8 / len(dokum)
for i, (dad, ((s, _), renk)) in enumerate(dokum.items()):
    for ax, j in ((a1, 0), (a2, 1)):
        ax.barh(y + (i - (len(dokum) - 1) / 2) * h, [s[b][j] for b, _ in BOLGE], height=h * 0.92, color=renk, label=dad)
for ax, xl in ((a1, '$C_N$ katkısı'), (a2, '$C_m$ katkısı')):
    ax.axvline(0, color=GRI, lw=0.6)
    ax.set_xlabel(xl)
    ax.grid(axis='y', visible=False)
a1.set_yticks(y, [b for b, _ in BOLGE])
a1.invert_yaxis()
f.legend(*a1.get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(0.55, 0.0), ncol=len(dokum))
kaydet(f, 'bilesen.pdf')

# Yüzey basıncı: en ince ağın α 5° vakası, üst yüzey, yarım model simetri düzleminde aynalanmış
CP_VAKA = list(dokum)[-1]
(_, g), _ = dokum[CP_VAKA]
ust = g['nrm'][:, 2] > 0.3
p = [g['nok'][fc][:, :2] for fc, u in zip(g['yuz'], ust) if u]
c = g['Cp'][ust]
f, ax = plt.subplots(figsize=(6.3, 2.9))
norm = TwoSlopeNorm(vmin=-1.6, vcenter=0, vmax=0.6)
for yon in (1, -1):
    ax.add_collection(PolyCollection([q * [1, yon] for q in p], array=c, cmap='RdBu_r', norm=norm, edgecolors='none',
                                     rasterized=True))
ax.axvline(X0, color=SIYAH, lw=0.7, ls=(0, (4, 2)))
ax.set_aspect('equal')
ax.grid(False)
ax.set_xlim(-0.005, 0.40)
ax.set_ylim(-0.125, 0.125)
ax.set_xlabel('x (m)')
ax.set_ylabel('y (m)')
cb = f.colorbar(ax.collections[0], ax=ax, fraction=0.03, pad=0.02)
cb.set_label('$C_p$ (mavi: emme, kırmızı: basınç)', fontsize=8)
kaydet(f, 'cp_ust.pdf')


# Tablolar
def fmt(x, n=3):
    return f'{x:+.{n}f}'.replace('+', '$+$').replace('-', '$-$')


def okunur(v):
    if v == 'kaba_a5_b0_SpalartAllmaras':
        return 'v1 kaba, Spalart-Allmaras'
    for aile, sting, onek in sorted(SERI, key=lambda s: -len(s[2])):
        if v.startswith(onek):
            return f"{aile} {'sting' + chr(39) + 'li ' if sting else ''}{'(yarım)' if aile.startswith('v2') else ''}".strip()
    return v


TMd = {float(r['alfa']): r for r in tm}
sat = []
for v, r in sorted(ozet.items(), key=lambda x: (float(x[1]['alfa']), x[0])):
    a = float(r['alfa'])
    t = TMd.get(a)   # TM-86717'de ölçülmeyen açı (α 2.5) tire ile
    tmf = (lambda k, f: f(float(t[k]))) if t else (lambda k, f: '—')
    cn = f"{float(r['CN']):.3f}".replace('-', '$-$')
    sat.append(f"{okunur(v)} & {a:g} & {cn} & {tmf('CN', lambda x: f'{x:.2f}')} & {fmt(float(r['Cm']))} & "
               f"{float(r['Cm_yari']):.3f} & {tmf('Cm', fmt)} & {float(r['CA']):.3f} & {float(r['CA_taban']):.3f} & "
               f"{tmf('CA', lambda x: f'{x:.3f}')} \\\\")
(open(os.devnull, 'w') if EN else open(os.path.join(TAB, 'kosular.tex'), 'w', encoding='utf-8')).write('\n'.join(sat) + '\n')

# V&V 20: S en ince ağdan, varsa sting'li koşudan; u_num = en büyük(yineleme yarı aralığı, iki ağ GCI: Fs 3, p 2);
# u_girdi = 0.2° × CFD eğimi; u_deney = TM-86717'nin okuma belirsizliği 0.01
TERCIH = ['ince_v2_yarim_sting', 'orta_v2_yarim_sting', 'kaba_v2_yarim_sting', 'kaba_sting', 'orta', 'kaba']
CIFT = [('orta_v2_yarim_sting', 'ince_v2_yarim_sting'), ('kaba_v2_yarim_sting', 'orta_v2_yarim_sting'), ('kaba', 'orta')]
EGIM = {'Cm': {0: 0.0077, 5: 0.0077, 10: 0.0051}, 'CN': {0: 0.0553, 5: 0.0553, 10: 0.0668}}


def vaka(sev, a):
    return ozet.get(f'{sev}_a{a:g}_b0')


def gci(k, a, p):
    for k1, k2 in CIFT:
        if vaka(k1, a) and vaka(k2, a):
            r = (HUCRE[k2] / HUCRE[k1]) ** (1 / 3)
            return 3 * abs(float(vaka(k2, a)[k]) - float(vaka(k1, a)[k])) / (r ** p - 1), 'v2' if k1.startswith(('kaba_v2', 'orta_v2')) else 'v1'
    return 0.0, '—'


vv, duy = [], []
for k in ('Cm', 'CN'):
    for a in (0, 5, 10):
        sev = next(s for s in TERCIH if vaka(s, a))
        S, D = float(vaka(sev, a)[k]), float(TMd[a][k])
        u_it = float(vaka(sev, a)[k + '_yari'])
        g2, cift = gci(k, a, 2)
        u_num, u_g = max(u_it, g2), 0.2 * EGIM[k][a]
        u_val = math.sqrt(u_num ** 2 + u_g ** 2 + 0.01 ** 2)
        oran = abs(S - D) / u_val
        karar = ('red' if oran > 2 else 'kabul') + ('†' if cift == '—' else '') + ('*' if oran <= 2 and u_num > abs(S - D) else '')
        if cift == 'v1' and sev.startswith('kaba_v2'):   # başka aileden vekil ağ belirsizliği: karar yok
            karar = 'karar yok‡'
        vv.append((k, a, okunur(f'{sev}_a{a:g}_b0'), S, D, S - D, u_num, cift, u_g, u_val, oran, karar))
        # Duyarlılık: p = 1 ile GCI; TM sınırları düzgün dağılımla standart belirsizliğe (÷√3)
        g1 = max(u_it, gci(k, a, 1)[0])
        o1 = abs(S - D) / math.sqrt(g1 ** 2 + u_g ** 2 + 0.01 ** 2)
        o3 = abs(S - D) / math.sqrt(u_num ** 2 + (u_g / math.sqrt(3)) ** 2 + (0.01 / math.sqrt(3)) ** 2)
        duy.append((k, a, o1, o3))
(open(os.devnull, 'w') if EN else open(os.path.join(TAB, 'vv.tex'), 'w', encoding='utf-8')).write('\n'.join(
    f"${'C_m' if k == 'Cm' else 'C_N'}$ & {a} & {ad_} & {fmt(S)} & {fmt(D)} & {fmt(E)} & {un:.3f} ({c}) & {ug:.3f} & 0.010 & "
    f"{uv:.3f} & {o:.1f} & {kr} \\\\" for k, a, ad_, S, D, E, un, c, ug, uv, o, kr in vv) + '\n')

print(f'tünel α5 (7 set): {T5_ORT:+.4f} ± {T5_SIG:.4f}; yüzey şekli: {CP_VAKA}')
for s, d in zip(vv, duy):
    print(f'{s[0]} α{s[1]:2d} {s[2]:26s} S {s[3]:+.4f} D {s[4]:+.4f} E {s[5]:+.4f} u_num {s[6]:.4f} ({s[7]}) u_val {s[9]:.4f} '
          f'|E|/u {s[10]:.1f} {s[11]} | p=1: {d[2]:.1f}  TM÷√3: {d[3]:.1f}')
for dad, ((s, _), _) in dokum.items():
    print(dad, '  '.join(f'{b}: {cn:+.3f}/{cm:+.3f}' for b, (cn, cm) in s.items()))
