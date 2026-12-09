CURR_SCRIPT_DIR=$(dirname "${BASH_SOURCE[0]}")
conf_file="${CURR_SCRIPT_DIR}/../.conf.sh"

if [ ! -f "$conf_file" ]; then
    echo "Unable to find configuration file at: [$conf_file]" >&2
    echo "Exiting..." >&2
    kill -9 $$
else
    source "$conf_file"
fi


ENVDIR="${TINYHLANET_DIR}/.env/deephlaffy"
if [ -d "$ENVDIR" ]; then
    source "${ENVDIR}/bin/activate"
    PY="${ENVDIR}/bin/python3"
else
    PY="python"
fi

TRAINPY="${CURR_SCRIPT_DIR}/train.py"
BASE_OUTPUT_DIR="${PROJROOT}/results/01-ablation-study"

run_model() {
    # Fixed hyperparameters
    local nmodels=3
    local max_prot_size=1000
    local wsize=50
    local batch_size=256
    local output_dir="${BASE_OUTPUT_DIR}/p${max_prot_size}"

    local base_cmd="CUDA_VISIBLE_DEVICES='-1' $PY $TRAINPY"
    local hyperparams="$1"
    local other_opts="-l ${max_prot_size} -w ${wsize} -d ${output_dir} -b ${batch_size}"


    local seedlim=$(echo "${nmodels} - 1" | bc)
    for seed in $(seq 0 "$seedlim"); do
        full_cmd="${base_cmd} ${other_opts} -s ${seed}"
        if [ ! -z "$hyperparams" ]; then
            full_cmd="${full_cmd} ${hyperparams}"
        fi
        echo "$full_cmd"
        if [ -z "$DRYRUN" ]; then
            echo "Running..."
            eval "$full_cmd"
        fi
    done

}

tpm_conf="-T"
len_conf="-L"
lstm_conf="-C gelu64_gelu16 -D 64"
seq_conf="-S 8"
epi_conf="-E"


# Full model
hyper1="${tpm_conf} ${lstm_conf} ${seq_conf} ${epi_conf}"
run_model "$hyper1"

# TPM + Seq model
hyper2="${tpm_conf} ${lstm_conf} ${seq_conf}"
run_model "$hyper2"

# TPM + Epi model
hyper3="${tpm_conf} ${lstm_conf} ${epi_conf}"
run_model "$hyper3"

# Seq + Epi model
hyper4="${lstm_conf} ${seq_conf} ${epi_conf}"
run_model "$hyper4"

# TPM + Len model
hyper5="${tpm_conf} ${len_conf}"
run_model "$hyper5"

# TPM model
hyper6="${tpm_conf}"
run_model "$hyper6"

# Seq model
hyper7="${lstm_conf} ${seq_conf}"
run_model "$hyper7"
 
# Epi model
hyper8="${lstm_conf} ${epi_conf}"
run_model "$hyper8"

# Length model
hyper9="${len_conf}"
run_model "$hyper9"

