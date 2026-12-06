"""Biten vakaların katsayıları tek tabloda: her sonuc/<vaka>/ için katsayi.py yeniden çalıştırılır (son N iterasyon), satırlar
sonuc/ozet.csv'ye yazılır: ağ seviyesi, model, α, β, katsayılar ve yarı aralıkları, TM-86717 değerleri. Vaka adı
<seviye>_a<α>_b<β>[_<model>]; model yoksa kOmegaSST. Kullanım: python -I ozet.py [N]"""
import csv
import os
import re
import subprocess
import sys

sys.stdout.reconfigure(encoding='utf-8')
BURADA = os.path.dirname(os.path.abspath(__file__))
N = sys.argv[1] if len(sys.argv) > 1 else '500'
KATSAYI = ('CN', 'CA', 'Cm', 'CY', 'Cn', 'Cl')
satirlar = []
for vaka in sorted(os.listdir(os.path.join(BURADA, 'sonuc'))):
    if not os.path.isdir(os.path.join(BURADA, 'sonuc', vaka, 'postProcessing')):
        continue
    cikti = subprocess.run([sys.executable, '-I', os.path.join(BURADA, 'katsayi.py'), vaka, N], capture_output=True,
                           text=True, encoding='utf-8', check=True).stdout.splitlines()
    m = re.match(r'(\w+?)_a([\d.]+)_b([\d.]+)(?:_(\w+))?$', vaka)
    bas = re.search(r'α (\S+)°, β (\S+)°; (\d+) iterasyon', cikti[0])
    s = {'vaka': vaka, 'seviye': m.group(1), 'model': m.group(4) or 'kOmegaSST', 'alfa': bas.group(1),
         'beta': bas.group(2), 'iterasyon': bas.group(3)}
    for satir in cikti[2:]:
        p = satir.split()
        if p and p[0] in KATSAYI:
            s.update({p[0]: p[1], p[0] + '_yari': p[2], p[0] + '_taban': p[3], 'TM_' + p[0]: p[4]})
    satirlar.append(s)
    print(f'{vaka:28s} CN {s["CN"]:>8s} (TM {s["TM_CN"]:>7s})  Cm {s["Cm"]:>8s} (TM {s["TM_Cm"]:>7s})  CA {s["CA_taban"]:>7s}')
alanlar = list(satirlar[0]) if satirlar else []
with open(os.path.join(BURADA, 'sonuc', 'ozet.csv'), 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=alanlar)
    w.writeheader()
    w.writerows(satirlar)
print(f'{len(satirlar)} vaka -> sonuc/ozet.csv')
