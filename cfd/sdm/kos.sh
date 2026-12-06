#!/bin/bash
# SDM vakası: bash kos.sh <kaba|orta|ince> <alfa> <beta> [iterasyon] [RAS modeli]. ag_<seviye> ağı kopyalanır; serbest akış
# (α, β) yönünde verilir: U/V = (cos α cos β, -sin β, sin α cos β), gövde ekseni x arkaya, y sağa, z yukarı. Model
# varsayılanı kOmegaSST, başkasında vaka adına _<model> eklenir. rhoSimpleFoam 8 süreçle; yeniden çağrılınca son yazılan
# adımdan sürer. Seviye adı ağ klasörünü seçer (ag.sh'deki yapı adıyla: kaba_sting). postProcessing (p∞ integrali dahil),
# akış yönü ve log sonu repo'ya: cfd/sdm/sonuc/<vaka>/
# Gövde fonksiyonda: bash betiği baştan okur, koşu sürerken dosyanın değişmesi çalışanı bozmaz.
ana() {
    source /usr/lib/openfoam/openfoam2512/etc/bashrc   # set -e'den önce: bashrc'deki sınamalar sıfır dışı döner
    set -eo pipefail
    export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
    local KAYNAK SEV=$1 ALFA=$2 BETA=$3 ITER=${4:-2000} MODEL=${5:-kOmegaSST} AG AD D UMAG S
    KAYNAK=$(dirname "$(readlink -f "$0")")
    AG=/root/cfd/sdm/ag_$SEV
    [ -d "$AG/constant/polyMesh" ] || { echo "önce: bash ag.sh $SEV"; exit 1; }
    AD=${SEV}_a${ALFA}_b${BETA}
    [ "$MODEL" = kOmegaSST ] || AD=${AD}_$MODEL
    D=/root/cfd/sdm/$AD
    mkdir -p "$D/constant" && cd "$D"
    if [ ! -d processor0 ]; then
        cp -r "$KAYNAK/sablon/system" "$KAYNAK/sablon/0.orig" .
        cp "$KAYNAK/sablon/constant/thermophysicalProperties" "$KAYNAK/sablon/constant/turbulenceProperties" constant/
        [[ $SEV == *lm* ]] && cp -r "$KAYNAK/sablon_lm/." .   # duvar çözümlü ağ: k = 0 duvar, geçiş alanları, Tu
        sed -i "s/^\( *RASModel *\).*;/\1$MODEL;/" constant/turbulenceProperties   # #include'lar açılmasın diye sed
        cp -r "$AG/constant/polyMesh" constant/
        UMAG=$(foamDictionary -entry Umag -value system/akis)
        awk -v a="$ALFA" -v b="$BETA" -v u="$UMAG" 'BEGIN { d = atan2(0, -1) / 180
            printf "alfa %s;\nbeta %s;\nUinf (%.8f %.8f %.8f);\n", a, b, u*cos(a*d)*cos(b*d), -u*sin(b*d), u*sin(a*d)*cos(b*d) }' > system/yon
        cp -r 0.orig 0
        decomposePar > log.decomposePar 2>&1
    fi
    if [ ! -d postProcessing/govde ]; then   # kuvvetlerdeki p∞ payı (katsayi.py çıkarır); eski vakalara da
        [ -f system/basincIntegral ] || cp "$KAYNAK/sablon/system/basincIntegral" system/
        rhoSimpleFoam -postProcess -dict system/basincIntegral -time 0 > log.basincIntegral 2>&1
    fi
    foamDictionary -entry endTime -set "$ITER" system/controlDict > /dev/null
    SECONDS=0
    mpirun -np 8 rhoSimpleFoam -parallel > log.rhoSimpleFoam 2>&1
    echo "vaka $AD: ${SECONDS} s"
    S=$KAYNAK/sonuc/$AD
    mkdir -p "$S/postProcessing"
    cp -r postProcessing/. "$S/postProcessing/"
    cp system/yon "$S/"
    tail -n 60 log.rhoSimpleFoam > "$S/log_son.txt"
}
ana "$@"; exit
