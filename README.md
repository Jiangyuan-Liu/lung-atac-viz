# LungATACViz  
[![R](https://img.shields.io/badge/R-%3E%3D3.6.1-blue)](https://www.r-project.org/)  
[![Shiny](https://img.shields.io/badge/Shiny-App-orange)](https://shiny.posit.co/)  
[![Docker](https://img.shields.io/badge/Docker-Ready-brightgreen)](https://www.docker.com/)  

**LungATACViz** is an R package and Shiny web application specifically **designed to explore the data associated with the publication**:  
*Benway CJ, et al. Regulation of COPD Risk Loci by Airway Epithelium Chromatin Accessibility and Gene Expression.*  
Am J Respir Cell Mol Biol. 2021. [DOI:10.1165/rcmb.2020-0475OC](https://www.atsjournals.org/doi/10.1165/rcmb.2020-0475OC)  

This tool integrates COPD GWAS loci, ATAC-seq data, DeltaSVM scores, RNA-seq datasets, and other genomic annotations to provide a **user-friendly, interactive interface** for exploring and visualizing key findings.  
It enables seamless navigation of COPD credible sets in lung open chromatin regions (OCRs) and produces **publication-quality figures** to facilitate data interpretation.  
For a detailed description of the methods and datasets, see the [data supplement](https://www.atsjournals.org/doi/suppl/10.1165/rcmb.2020-0475OC/suppl_file/benway_data_supplement.pdf).

---

## 🚀 Quick Start: Run with Docker

1. **Download & Extract ZIP**
   - [📦 Dockerfile_LungATACViz.zip (Google Drive)](https://drive.google.com/file/d/1Aqaa9ttgM5-dJNBXSem5ZtN_UqTekIsV/view?usp=sharing)
   ```bash
   unzip Dockerfile_LungATACViz.zip
   cd Dockerfile_LungATACViz
   ```

2. **Build Docker Image**
   ```bash
   docker build -t lung_atac_viz .
   ```

3. **Run Docker Container**
   ```bash
   docker run -d --rm -p 8787:8787 -e PASSWORD=lungatacviz lung_atac_viz
   ```
   - Access RStudio: [http://localhost:8787](http://localhost:8787)
     - Username: `rstudio`
     - Password: `lungatacviz`

4. **Launch Shiny App in RStudio**
   ```r
   library(LungATACViz)
   Run_Gviz_Shiny_app()
   ```

5. **Stop Container**
   ```bash
   docker ps # List all running containers
   docker stop <container_id> # Stop a specific container
   ```

---

## Features

- Visualize COPD GWAS loci with ATAC-seq signal, DeltaSVM predictions, and RNA-seq expression.  
- Interactively explore genomic regions using a Shiny web application.  
- Save publication-ready plots as PDFs.  
- Record selected genomic regions and export as tables.  
- Use `Gviz_plot()` to generate customized plots outside the Shiny app.  
- Run via RStudio or Docker for reproducibility.

---

## Download

Download the latest **LungATACViz** package and Dockerfile as a ZIP file:  
[📦 Download from Google Drive](https://drive.google.com/file/d/1Aqaa9ttgM5-dJNBXSem5ZtN_UqTekIsV/view?usp=sharing)

> **Note:** The `inst/` folder containing large datasets is **not included in the GitHub repo** to save space.  
> Use the ZIP file to get the complete data and package.

---

## Installation

After downloading and extracting the ZIP file:

```r
install.packages("/path/to/LungATACViz.tar.gz", repos = NULL, type = "source")
library(LungATACViz)
```

---

## Launching the Shiny App

```r
Run_Gviz_Shiny_app()
```

- Click **Open in Browser** when prompted.
- Select SNPs, window size, and tracks from the interface.
- Save plots and export recorded regions.

---

### Shiny App UI Overview

| Panel              | Description                                                                 |
|--------------------|-----------------------------------------------------------------------------|
| **Plot Tab**       | Select SNP, tracks, window size, and generate plots.                        |
| **Download Plot**  | Export plots as PDF, customize width/height.                               |
| **Table Tab**      | Review and download recorded genomic regions.                              |

#### Plot Tab
![](images/shiny_app.png)

#### Table Tab
![](images/recorded_regions.png)

---

## Creating Plots Outside the Shiny App

```r
pdf("my_Gviz_plot.pdf", width = 12, height = 20)
Gviz_plot(
  chr = "chr1",
  rsloc = 218689155,
  window = 1000000,
  tracks = c("gtrack", "LF_1_1_MACS2", "COPD_GWAS", "DeltaSVM_LF", "ucscGenes")
)
dev.off()
```

Example plot:  
![](images/example_plot.png)

---

## Package Citations
- **shiny** – Chang W, Cheng J, Allaire J, Sievert C, Schloerke B, Xie Y, Allen J, McPherson J, Dipert A, Borges B (2025). *shiny: Web Application Framework for R.* R package version 1.9.1. [https://shiny.rstudio.com](https://shiny.rstudio.com)
- **shinydashboard** – Chang W, Borges Ribeiro B (2021). *shinydashboard: Create Dashboards with Shiny.* R package version 0.7.2. [https://CRAN.R-project.org/package=shinydashboard](https://CRAN.R-project.org/package=shinydashboard)
- **shinyWidgets** – Perrier V, Meyer F, Granjon D (2023). *shinyWidgets: Custom Inputs Widgets for Shiny.* R package version 0.8.2. [https://CRAN.R-project.org/package=shinyWidgets](https://CRAN.R-project.org/package=shinyWidgets)
- **data.table** – Barrett T, Dowle M, Srinivasan A, Gorecki J, Chirico M, Hocking T, Schwendinger B, Krylov I (2025). *data.table: Extension of 'data.frame'.* R package version 1.17.99. [https://github.com/Rdatatable/data.table](https://github.com/Rdatatable/data.table)
- **DT** – Xie Y, Cheng J, Tan X (2023). *DT: A Wrapper of the JavaScript Library DataTables.* R package version 0.31. [https://rstudio.github.io/DT/](https://rstudio.github.io/DT/)
- **Gviz** – Hahne F, Ivanek R (2016). *Visualizing Genomic Data Using Gviz and Bioconductor.* In: Mathé E., Davis S. (eds) Statistical Genomics. Methods in Molecular Biology, vol 1418. Humana Press, New York, NY. [https://bioconductor.org/packages/Gviz](https://bioconductor.org/packages/Gviz)

## Citation

If you use **LungATACViz**, please cite:  
Benway CJ, et al. *Regulation of COPD Risk Loci by Airway Epithelium Chromatin Accessibility and Gene Expression.*  
Am J Respir Cell Mol Biol. 2021. [DOI:10.1165/rcmb.2020-0475OC](https://www.atsjournals.org/doi/10.1165/rcmb.2020-0475OC)

---

## Folder Structure

```
lung-atac-viz/
├── .gitignore
├── README.md
├── Dockerfile
├── LungATACViz/
│   ├── DESCRIPTION
│   ├── NAMESPACE
│   ├── R/
│   ├── man/
│   ├── data/
│   └── inst/         # ignored in git
└── images/
    ├── shiny_app.png
    ├── recorded_regions.png
    └── example_plot.png
```
