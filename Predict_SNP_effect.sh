#!/usr/bin/env bash
set -euo pipefail

TF=$1
jobid=$2
SequenceFile=$3
pdb=$4
template=$5
inputtype=$6

. ./env_setup.sh
command -v modcrelib >/dev/null || {
    echo "Install ModCRElib in the active environment as described in README.md." >&2
    exit 1
}
pdb_db="${MODCRE_PDB_DIR:-$PWD/ModCRElib/pdb}"
pbm_db="${MODCRE_PBM_DIR:-$PWD/ModCRElib/pbm}"
for database in "$pdb_db" "$pbm_db"; do
    if [[ ! -d "$database" ]]; then
        echo "Missing ModCRElib database: $database" >&2
        exit 1
    fi
done
export MODCRE_PDB_DIR="$(realpath "$pdb_db")"
export MODCRE_PBM_DIR="$(realpath "$pbm_db")"

echo "Running ModCRElib pipeline for $TF on $jobid"
mkdir "Output_"$jobid
echo "converting rsids if necessary"
if [[ "$inputtype" == "file" || "$inputtype" == "rsid" ]]; then
    SequenceFile=$(python Multi_rsid2seqfile.py "$SequenceFile" "$TF" "$jobid" "$inputtype")
fi
#SequenceFile=$(python Multi_rsid2seqfile.py "$SequenceFile" "$TF" "$jobid" "$inputtype")
echo "Sequence file saved in $SequenceFile"
mkdir "Output_"$jobid"/models_"$jobid
model_dir="Output_${jobid}/models_${jobid}"
model=$(python rename_pipeline_model.py "$pdb" "$template" "$TF" "$model_dir")

echo "Generating PWMs from Model"
template_options=()
if [[ "$template" != "general" ]]; then
    template_options+=(--auto --known)
fi
modcrelib pwm -i "$model_dir" -o "Output_$jobid/pwm_$jobid" \
    --pdb "$MODCRE_PDB_DIR" --pbm "$MODCRE_PBM_DIR" --refine 2 \
    --dummy "Output_$jobid/dummy_$jobid" "${template_options[@]}"
echo "Generating thread files"
modcrelib thread --standard --dummy "Output_$jobid/dummy_$jobid" -i "$model" \
    -o "Output_$jobid/threads_$jobid" --pdb "$MODCRE_PDB_DIR" --pbm "$MODCRE_PBM_DIR" \
    --seq Ref1.fa --dna agctggc --delta 1 \
    --pwm "Output_$jobid/pwm_$jobid/$(basename "${model%.pdb}").meme" \
    --verbose "${template_options[@]}"
#END of Model Handeling

#Now getting all of necessary binding site sequences


threadfiles=( $(ls Output_$jobid/threads_$jobid/*txt) )
threadfile="${threadfiles[0]}"
BindingSequence="${threadfile##*_}"
BindingSequence="${BindingSequence%.txt}"
BindingLength=${#BindingSequence}
echo "Finished first stage"
python Getinput.py --ASBInput "$SequenceFile" --tf "$TF" --length "$BindingLength" --jobID "$jobid"



bash prepare_scoreInput.sh ${jobid} "$TF"
echo "threads : Output_$jobid/threads_$jobid/${TF}_threads      scores : Output_$jobid/threads_$jobid/${TF}_scores" 

rm -f Output_$jobid/threads_$jobid/${TF}_threads/*txt

#exit 0

cd Output_$jobid/threads_$jobid/${TF}_threads || exit 1
python create_threads.py
total=$(($(ls | wc -l)-2))
threadfiles=( $(ls *txt) )
cd ../../..
echo "Finished prep for $TF"
echo "total thread files created: $total"


cp ScorerBoiler.sh  Scorer_${jobid}.sh

echo "dummy=\"${jobid}_dummy\"" >> "Scorer_${jobid}.sh"

if [[ "$template" == "general" ]]; then
	for thread in "${threadfiles[@]}"; do
		echo "modcrelib score --threading --dummy \$dummy -i Output_$jobid/threads_$jobid/${TF}_threads/$thread  --norm -o Output_$jobid/threads_$jobid/${TF}_scores/${thread%.txt} --pdb \"\$pdb\" --pbm \"\$pbm\" --verbose " >> "Scorer_${jobid}.sh"
	done
else
	for thread in "${threadfiles[@]}"; do
                echo "modcrelib score --threading --dummy \$dummy -i Output_$jobid/threads_$jobid/${TF}_threads/$thread  --norm -o Output_$jobid/threads_$jobid/${TF}_scores/${thread%.txt} --pdb \"\$pdb\" --pbm \"\$pbm\" --verbose --auto --known " >> "Scorer_${jobid}.sh"
	done
fi

#for thread in "${threadfiles[@]}"; do
#    echo "python ModCRElib/exe/scorer.py --threading --dummy \$dummy -i Output_$jobid/threads_$jobid/${TF}_threads/$thread  --norm -o Output_$jobid/threads_$jobid/${TF}_scores/${thread%.txt} --pdb \$pdb --pbm \$pbm  --verbose  --auto --known " >> "Scorer_${jobid}.sh"
#done



bash Scorer_${jobid}.sh

firstfile="${threadfiles[0]}"
prefix="${firstfile%_*}_" 


python processScores.py $TF $prefix $jobid
python predict.py  Output_$jobid/ModelInput_$jobid.tsv  Output_$jobid/Predictions_$jobid.tsv

rm -rf ${jobid}_dummy_[0-9]*
rm -rf Scorer_${jobid}.sh


