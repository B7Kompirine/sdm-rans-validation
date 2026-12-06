#!/bin/bash
# SDM ağı: bash ag.sh <kaba|orta|ince> [yapı]. /root/cfd/sdm/ag_<seviye>[_<yapı>] altında surfaceFeatureExtract, blockMesh,
# 8 süreçle snappyHexMesh, birleştirilmiş ağ (constant/polyMesh) ve checkMesh. Yapı adındaki parçalar: v2 (taşıyıcı yüzey
# bölgeli yüzey ve snappyHexMeshDict.v2), lm (v2 ile birlikte: geçiş modeli için duvar çözümlü tabakalar,
# snappyHexMeshDict.lm), yarim (y ≥ 0, simetri düzlemi, blockMeshDict.yarim), sting (sting'li yüzey);
# yüzey sdm_s[_v2][_sting].stl. Arka plan hücresi seviyeler arasında ~1.4 kat incelir; yüzey seviyeleri sabit olduğundan
# bütün ağ aynı oranda incelir (GCI için). snappyHexMesh sırasında sistem belleği 5 s'de bir örneklenir, tepe değer yazılır.
# Gövde fonksiyonda: bash betiği baştan okur, koşu sürerken dosyanın değişmesi çalışanı bozmaz.
ana() {
    source /usr/lib/openfoam/openfoam2512/etc/bashrc   # set -e'den önce: bashrc'deki sınamalar sıfır dışı döner
    set -eo pipefail
    export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
    local KAYNAK D N BELLEK YMIN=-3.5 STL=sdm_s
    KAYNAK=$(dirname "$(readlink -f "$0")")
    case $1 in
        kaba) N=(42 28 28) ;;
        orta) N=(60 40 40) ;;
        ince) N=(84 56 56) ;;
        *) echo "kullanım: ag.sh kaba|orta|ince [yapı]"; exit 1 ;;
    esac
    [[ $2 == *v2* ]] && STL=${STL}_v2
    [[ $2 == *sting* ]] && STL=${STL}_sting
    D=/root/cfd/sdm/ag_$1${2:+_$2}
    [ -e "$D" ] && { echo "$D zaten var"; exit 1; }
    mkdir -p "$D/constant/triSurface" && cd "$D"
    cp -r "$KAYNAK/sablon/system" .
    # minVol mutlak hacimdir (1e-13); ince ağda kanattaki ilk katman hücresinin yan piramidi (9.8e-14) altında kalıp katmanlar
    # çöker. Orta ağın göreli ölçütü için h³ ile ölçeklenir: 1e-13 × (60/84)³; sonraki tanım include edileni ezer.
    [ $1 = ince ] && echo "minVol 3.64e-14;" >> system/meshQualityDict
    [[ $2 == *lm* ]] && echo "minVol 1e-18;" >> system/meshQualityDict   # 2 µm tabakanın piramidi 2e-14–8e-14
    cp "$KAYNAK/sablon/constant/triSurface/$STL.stl" constant/triSurface/sdm_s.stl
    [[ $2 == *v2* ]] && cp system/snappyHexMeshDict.v2 system/snappyHexMeshDict
    [[ $2 == *lm* ]] && cp system/snappyHexMeshDict.lm system/snappyHexMeshDict
    if [[ $2 == *yarim* ]]; then
        cp system/blockMeshDict.yarim system/blockMeshDict
        YMIN=0
        N[1]=$((N[1] / 2))
    fi
    printf 'xmin -3.5; xmax 7.0; ymin %s; ymax 3.5; zmin -3.5; zmax 3.5;\nnx %d; ny %d; nz %d;\n' "$YMIN" "${N[@]}" > system/ag
    SECONDS=0
    surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1
    blockMesh > log.blockMesh 2>&1
    decomposePar > log.decomposePar 2>&1
    (while true; do free -m | awk '/Mem:/ {print $3}'; sleep 5; done) > bellek.log &
    BELLEK=$!
    mpirun -np 8 snappyHexMesh -parallel -overwrite > log.snappyHexMesh 2>&1
    kill $BELLEK
    reconstructParMesh -constant > log.reconstructParMesh 2>&1
    checkMesh -constant > log.checkMesh 2>&1 || true
    echo "ağ $1${2:+ $2}: ${SECONDS} s, snappyHexMesh sırasında bellek tepesi $(sort -n bellek.log | tail -n 1) MB"
    grep -E "^ +cells:|Max non-orthogonality|Max skewness|Mesh OK|Failed" log.checkMesh
    grep -E "^sdm_s_" log.snappyHexMesh | tail -n 4
}
ana "$@"; exit
