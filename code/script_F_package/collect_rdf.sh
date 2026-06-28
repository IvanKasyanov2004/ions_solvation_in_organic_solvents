#!/bin/bash
# =====================================
# collect_rdf.sh
# Собирает все RDF файлы из папок результатов в одну папку rdf_files/
#
# Запуск: ./collect_rdf.sh
# =====================================

RESULTS_DIR="results"
RDF_DIR="rdf_files"

mkdir -p "${RDF_DIR}"

echo "Собираем RDF файлы из ${RESULTS_DIR}/ → ${RDF_DIR}/"
echo ""

SUCCESS=0
MISSING=0

for MOL_DIR in ${RESULTS_DIR}/*/; do

    MOL_IDX=$(basename "${MOL_DIR}")

    # пропускаем папки вида #N#
    if [[ "${MOL_IDX}" == \#* ]]; then
        continue
    fi

    for RUN in run1 run2; do

        # .xvg файл с RDF
        XVG_SRC="${MOL_DIR}/${RUN}/rdf_Li_closest.xvg"
        XVG_DST="${RDF_DIR}/${MOL_IDX}_${RUN}_rdf.xvg"

        # .png график
        PNG_SRC="${MOL_DIR}/${RUN}/rdf.png"
        PNG_DST="${RDF_DIR}/${MOL_IDX}_${RUN}_rdf.png"

        if [ -f "${XVG_SRC}" ]; then
            cp "${XVG_SRC}" "${XVG_DST}"
            echo "  ${MOL_IDX}_${RUN}_rdf.xvg"
            SUCCESS=$(( SUCCESS + 1 ))
        else
            echo "  WARNING: ${MOL_IDX}/${RUN}: rdf_Li_closest.xvg не найден"
            MISSING=$(( MISSING + 1 ))
        fi

        if [ -f "${PNG_SRC}" ]; then
            cp "${PNG_SRC}" "${PNG_DST}"
            echo "  ${MOL_IDX}_${RUN}_rdf.png"
        fi

    done

done

echo ""
echo "Готово: скопировано=${SUCCESS}, не найдено=${MISSING}"
echo "Файлы в ${RDF_DIR}/"
