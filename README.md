# Fragpipe peptide ranking

### To reproduce the code in this repository

1. Clone the repository:
```
git clone git@github.com:rokitalab/fragpipe-peptide-ranking.git
```

2. Pull Docker container:
```
docker pull pgc-images.sbgenomics.com/rokita-lab/peptide-rank:v1.0.0
```

3. Start the Docker container

From the `fragpipe-peptide-ranking` folder, run:

```
docker run --platform linux/amd64 --name <CONTAINER_NAME> -d -e PASSWORD=pass -p 8787:8787 -v $PWD:/home/rstudio/fragpipe-peptide-ranking pgc-images.sbgenomics.com/rokita-lab/peptide-rank:v1.0.0
```

Users can also run Rstudio in the project docker container from a web browser using the instructions below:

__Local Development in Rstudio__ (Max OS X and Linux users only)

```
docker run --platform linux/amd64 --name <CONTAINER_NAME> -d -e PASSWORD=pass -p 8787:8787 -v $PWD:/home/rstudio/tumor-enriched-splicing pgc-images.sbgenomics.com/rokita-lab/splicing-neoepitopes:latest
```

Then, navigate to `localhost:8787` in your web browser. The username for login is `rstudio` and the password will be whatever password is set in the `docker run` command above (default: `pass`).

__Development using Amazon EC2, depending on your open ports__

```
docker run --platform linux/amd64 --name <CONTAINER_NAME> -d -e PASSWORD=pass -p 8787:8787 -v $PWD:/home/rstudio/fragpipe-peptide-ranking pgc-images.sbgenomics.com/rokita-lab/peptide-rank:v1.0.0
```

Then, paste the instance IP address into your browser to start Rstudio. 

4. Execute the shell within the docker image; from the `tumor-enriched-splicing` folder, run: 
```
docker exec -ti <CONTAINER_NAME> bash
```

5.  


