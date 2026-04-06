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

## Run bash script to copy files locally
```
bash copy-cavatica-local.sh childrens-bti/rood-impact-harmonization-impact002
```

## Run scripts locally to run ranking
```
cd /home/ubuntu/fragpipe-peptide-ranking/analyses/impact-peptide-ranking
bash run-peptide-ranking.sh --patient_id IMPACT002
```