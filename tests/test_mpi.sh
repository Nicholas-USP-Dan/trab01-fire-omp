#!/usr/bin/env bash
# Compara a saída de fire_seq (Trabalho 1) com a de fire_mpi_omp, ignorando a
# linha "tempo:", variando o número de processos MPI e de threads OpenMP.
#
# Uso:  bash tests/test_mpi.sh [entradas...]
#       NPS="1 2 4" TS="1 2" bash tests/test_mpi.sh     (sobrescreve as listas)
#
# - Entradas válidas: para cada T em $TS gera uma cópia da entrada com o 4º
#   campo da 1ª linha trocado por T e executa com cada NPrc em $NPS.
# - Entradas inválidas (fire_seq termina com erro): verifica que fire_mpi_omp
#   também termina com erro, sem imprimir resultados e sem travar.

set -u
cd "$(dirname "$0")/.."

NPS="${NPS:-1 2 3 4 5 8}"
TS="${TS:-1 2 4}"
MPIRUN=(mpirun --oversubscribe --bind-to none)
TIMEOUT=300

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

if [ $# -gt 0 ]; then
    arquivos=("$@")
else
    arquivos=(tests/*.txt tests/mpi/*.txt entrada_carga_*.txt)
fi

total_ok=0
total_falhas=0

for f in "${arquivos[@]}"; do
    ./fire_seq "$f" >"$tmp/seq.out" 2>/dev/null
    st_seq=$?

    if [ $st_seq -ne 0 ]; then
        # Entrada inválida
        falhou=0
        for np in 1 2 4; do
            timeout $TIMEOUT "${MPIRUN[@]}" -np "$np" ./fire_mpi_omp "$f" >"$tmp/mpi.out" 2>/dev/null
            st=$?
            if [ $st -eq 0 ] || [ $st -eq 124 ] || [ -s "$tmp/mpi.out" ]; then
                echo "FALHA $f (entrada inválida, np=$np, status=$st)"
                falhou=1
            fi
        done
        if [ $falhou -eq 0 ]; then
            echo "OK    $f (inválida, rejeitada com np=1,2,4)"
            total_ok=$((total_ok + 3))
        else
            total_falhas=$((total_falhas + 1))
        fi
        continue
    fi

    grep -v '^tempo:' "$tmp/seq.out" >"$tmp/esperado"
    combinacoes=0
    falhas=0

    for T in $TS; do
        awk -v t="$T" 'NR == 1 { $4 = t } { print }' "$f" >"$tmp/entrada.txt"

        for np in $NPS; do
            timeout $TIMEOUT "${MPIRUN[@]}" -np "$np" ./fire_mpi_omp "$tmp/entrada.txt" 2>/dev/null |
                grep -v '^tempo:' >"$tmp/obtido"
            combinacoes=$((combinacoes + 1))

            if ! cmp -s "$tmp/esperado" "$tmp/obtido"; then
                echo "FALHA $f (np=$np, T=$T)"
                diff "$tmp/esperado" "$tmp/obtido" | head -6
                falhas=$((falhas + 1))
            fi
        done
    done

    if [ $falhas -eq 0 ]; then
        checksum=$(grep '^checksum:' "$tmp/esperado" | cut -d' ' -f2)
        echo "OK    $f ($combinacoes combinações, checksum $checksum)"
    fi
    total_ok=$((total_ok + combinacoes - falhas))
    total_falhas=$((total_falhas + falhas))
done

echo "----"
echo "execuções corretas: $total_ok, falhas: $total_falhas"
[ $total_falhas -eq 0 ]
