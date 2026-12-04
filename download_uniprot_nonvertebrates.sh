HOST="https://rest.uniprot.org"
ENDPOINT="uniprotkb/stream"
PARAMS="compressed=true&format=fasta&query=(taxonomy_id:2759)+NOT+(taxonomy_id:7742)+AND+(reviewed:true)"

curl -fL "${HOST}/${ENDPOINT}?${PARAMS}" -o uniprot_sprot_euk_novert.faa.gz

