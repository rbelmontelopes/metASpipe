#!/usr/bin/env nextflow

// Process: download eggnog db v7
process download_eggnog_db {
    conda "${baseDir}/envs/eggnog_v3.yml"
    storeDir {"${params.db_cache_dir}"}

    output:
    path "eggnog7_db", emit: db_dir

    script:
    """
    PKG_DIR=\$(python -c "import os, eggnogmapper; print(os.path.dirname(os.path.dirname(eggnogmapper.__file__)))")
    mkdir -p "\${PKG_DIR}/data"

    mkdir -p eggnog7_db
    
    #Passing -D to download_eggnog_data.py skips downloading the 22 GB eggnog_proteins.dmnd that is used just if running diamond
    
    download_eggnog_data.py -y -D --data_dir "\$PWD/eggnog7_db"

    # Fetch uncompressed mmseqs/ directory directly (workaround for 404 on mmseqs.tar.gz)
    if [ ! -f "eggnog7_db/mmseqs/mmseqs.db" ]; then
        HOST="https://cgmlab.org"
        DIR_PATH="eggnog-mapper/emapper-3.0/data/mmseqs/"
        wget -r -np -nH --cut-dirs=3 -R "index.html*" \\
            -P "\$PWD/eggnog7_db" \\
            "\${HOST}/\${DIR_PATH}"
    fi
    """
}


