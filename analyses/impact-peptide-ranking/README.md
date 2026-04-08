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

Default example:
```
bash copy-cavatica-local.sh childrens-bti/rood-impact-harmonization-impact002
```

Project-specific local folder and BA list example:

```
bash copy-cavatica-local.sh childrens-bti/rood-impact-harmonization-impact005 cavatica-local-impact005 config/ba_dirs_impact005.txt
```

Arguments:

- arg 1: CAVATICA project path
- arg 2: local destination folder name
- arg 3: BA directory list file

## Run ranking workflow

Default example:
```
cd /home/ubuntu/fragpipe-peptide-ranking/analyses/impact-peptide-ranking
bash run-peptide-ranking.sh --patient_id IMPACT002
```

Project-specific local folder and BA list example:

```
cd /home/ubuntu/fragpipe-peptide-ranking/analyses/impact-peptide-ranking
bash run-peptide-ranking.sh --patient_id IMPACT005 --input_dir cavatica-local-impact005 --ba_list config/ba_dirs_impact005.txt
```

## Unmount project

After the workflow is done running, unmount the SBFS mount point:

```
sbfs unmount cavatica
```

If you used a different local mount directory, replace `cavatica` with that path.