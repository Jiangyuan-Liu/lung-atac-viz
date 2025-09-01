FROM bioconductor/release_core2:20200116

RUN mkdir /home/analysis

RUN R -e "install.packages(c('shinydashboard', 'shinyWidgets', 'DT'), repos='http://cran.rstudio.com/')"

COPY LungATACViz.tar.gz /home/analysis/LungATACViz.tar.gz

RUN R -e "install.packages('/home/analysis/LungATACViz.tar.gz', repos=NULL, type='source')"