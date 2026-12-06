#!/bin/bash
# Biten vakalardan yüzey örneği: bash yuzey_al.sh <vaka>... Son zaman birleştirilir (reconstructPar), şablondaki yuzeyOrnek
# yüzey basıncını ve duvar kayma gerilmesini yazar; govde.vtk -> sonuc/<vaka>/yuzey/ (yuzey_ciz.py okur).
ana() {
    source /usr/lib/openfoam/openfoam2512/etc/bashrc   # set -e'den önce: bashrc'deki sınamalar sıfır dışı döner
    set -eo pipefail
    local KAYNAK v T
    KAYNAK=$(dirname "$(readlink -f "$0")")
    for v in "$@"; do
        cd /root/cfd/sdm/$v
        cp "$KAYNAK/sablon/system/yuzeyOrnek" system/
        reconstructPar -latestTime > log.reconstructPar 2>&1
        T=$(foamListTimes -latestTime)
        rhoSimpleFoam -postProcess -dict system/yuzeyOrnek -time "$T" > log.yuzeyOrnek 2>&1
        mkdir -p "$KAYNAK/sonuc/$v/yuzey"
        cp "postProcessing/yuzey/$T/govde.vtk" "$KAYNAK/sonuc/$v/yuzey/"
        echo "$v: $T"
    done
}
ana "$@"; exit
