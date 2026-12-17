# 1. Once, when starting a new project
# install.packages("renv")
renv::init()


# 2. Populate the project library from existing R libraries
renv::hydrate(
  packages = c(
    "R.utils",
    "fs",
    "openxlsx2",
    "tidyverse",
    "copykat",
    "doParallel",
    "ggpubr",
    "msigdbr",
    "NMF",
    "Seurat",
    "UCell",
    "HGNChelper",
    "harmony",
    "presto"
  )
)


# 3. After installing packages and confirming analyses work
renv::settings$snapshot.type("all")
renv::snapshot()


# 4. Check consistency of the environment
renv::status()


# 5. When additional packages are needed
# renv::install("package_name")
# renv::snapshot()


# 6. ONLY when reconstructing a previously saved environment
# renv::restore()