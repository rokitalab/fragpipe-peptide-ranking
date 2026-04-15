# Mount CAVATICA Project

## Load module
```
module load sbfs/0.20.0
```

## Run configuration
```
sbfs configure
```

API endpoint [None]: https://cavatica-api.sbgenomics.com/v2
Authentication token [None]: (personal CAVATICA authentication token)

## Mount project
```
mkdir cavatica
sbfs mount --project childrens-bti/rood-impact-harmonization-impact002 cavatica
```

## Copy selected files locally

Project-specific local folder and BA list example:

```
mkdir -p cavatica-local-impact002
bash copy-cavatica-local.sh childrens-bti/rood-impact-harmonization-impact002 cavatica-local-impact002 config/ba_dirs_impact002.txt
```

Arguments:

- arg 1: CAVATICA project path
- arg 2: local destination folder name
- arg 3: BA directory list file

## Run ranking workflow

Run script 01 inside the Docker container named `peptide-rank` (started from image `pgc-images.sbgenomics.com/rokita-lab/peptide-rank:v1.0.0`):

Project-specific local folder and BA list example:

```
docker exec -ti peptide-rank bash -lc "cd /home/rstudio/fragpipe-peptide-ranking/analyses/impact-peptide-ranking && bash run-peptide-ranking.sh --patient_id IMPACT002 --input_dir cavatica-local-impact002 --ba_list config/ba_dirs_impact002.txt"
```

## Run heatmap script

After the ranking workflow finishes, run script 02 inside the same Docker container to generate the peptide score heatmap.

Project-specific local folder example:

```
docker exec -ti peptide-rank bash -lc "cd /home/rstudio/fragpipe-peptide-ranking/analyses/impact-peptide-ranking && Rscript 02-peptide_score_heatmap.R --patient_id IMPACT002 --input_dir cavatica-local-impact002"
```

## Copy final outputs to results

After script 01 and 02 finish for one run/patient, copy the three final output files from that patient folder inside your local input directory into `./results`.

Example:

```
cd /home/ubuntu/fragpipe-peptide-ranking/analyses/impact-peptide-ranking
PATIENT_ID=IMPACT002
INPUT_DIR=cavatica-local-impact002

mkdir -p results/${PATIENT_ID}
cp ${INPUT_DIR}/${PATIENT_ID}/${PATIENT_ID}_peptide_stats_summary.xlsx results/${PATIENT_ID}/
cp ${INPUT_DIR}/${PATIENT_ID}/${PATIENT_ID}_peptide_ranking.xlsx results/${PATIENT_ID}/
cp ${INPUT_DIR}/${PATIENT_ID}/${PATIENT_ID}_peptide_heatmap.pdf results/${PATIENT_ID}/
```

## Unmount project

After the workflow is done running, unmount the SBFS mount point:

```
sbfs unmount cavatica
```

If you used a different local mount directory, replace `cavatica` with that path.