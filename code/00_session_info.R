# ============================================================
# 00_session_info.R
# Record R version and package versions for code sharing
# ============================================================
R version 4.4.1 (2024-06-14)
Platform: aarch64-apple-darwin20
Running under: macOS Monterey 12.4

Matrix products: default
BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib 
LAPACK: /Library/Frameworks/R.framework/Versions/4.4-arm64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.0

locale:
[1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8

time zone: Europe/Berlin
tzcode source: internal

attached base packages:
[1] stats     graphics  grDevices utils     datasets  methods   base     

loaded via a namespace (and not attached):
  [1] graph_1.82.0                igraph_2.1.4                SCP_0.5.6                  
  [4] ica_1.0-3                   plotly_4.11.0               Formula_1.2-5              
  [7] SingleR_2.6.0               devtools_2.4.5              zlibbioc_1.50.0            
 [10] rvest_1.0.4                 tidyselect_1.2.1            bit_4.6.0                  
 [13] doParallel_1.0.17           clue_0.3-66                 lattice_0.22-7             
 [16] rjson_0.2.23                blob_1.2.4                  stringr_1.5.1              
 [19] urlchecker_1.0.1            S4Arrays_1.4.1              parallel_4.4.1             
 [22] Biobase_2.64.0              png_0.1-8                   cli_3.6.5                  
 [25] ggplotify_0.1.2             goftest_1.2-3               jjAnno_0.0.3               
 [28] purrr_1.1.0                 Signac_1.14.0               uwot_0.2.3                 
 [31] shadowtext_0.1.5            curl_6.4.0                  mime_0.13                  
 [34] evaluate_1.0.4              tidytree_0.4.6              coin_1.4-3                 
 [37] ComplexHeatmap_2.20.0       ggh4x_0.3.1                 stringi_1.8.7              
 [40] backports_1.5.0             rjags_4-17                  XML_3.99-0.18              
 [43] parallelDist_0.2.6          slingshot_2.12.0            httpuv_1.6.16              
 [46] AnnotationDbi_1.66.0        magrittr_2.0.3              clusterProfiler_4.12.6     
 [49] rappdirs_0.3.3              splines_4.4.1               RcppRoll_0.3.1             
 [52] ggraph_2.2.1                dplyr_1.1.4                 sctransform_0.4.2          
 [55] sessioninfo_1.2.3           DBI_1.2.3                   HDF5Array_1.32.1           
 [58] withr_3.0.2                 class_7.3-23                enrichplot_1.24.4          
 [61] lmtest_0.9-40               GSEABase_1.66.0             ggnewscale_0.5.2           
 [64] clustree_0.5.1              infercnv_1.20.0             tidygraph_1.3.1            
 [67] formatR_1.14                BiocManager_1.30.26         htmlwidgets_1.6.4          
 [70] fs_1.6.6                    S4Vectors_0.42.1            biomaRt_2.60.1             
 [73] SingleCellExperiment_1.26.0 ggrepel_0.9.6               princurve_2.1.6            
 [76] SparseArray_1.4.8           MatrixGenerics_1.16.0       annotate_1.82.0            
 [79] reticulate_1.43.0           zoo_1.8-14                  XVector_0.44.0             
 [82] knitr_1.50                  UCSC.utils_1.0.0            BiocGenerics_0.50.0        
 [85] foreach_1.5.2               patchwork_1.3.1             caTools_1.18.3             
 [88] grid_4.4.1                  data.table_1.17.8           ggtree_3.12.0              
 [91] rhdf5_2.48.0                R.oo_1.27.1                 RSpectra_0.16-2            
 [94] irlba_2.3.5.1               alabaster.schemas_1.4.0     fastDummies_1.7.5          
 [97] gridGraphics_0.5-1          ellipsis_0.3.2              SpatialExperiment_1.14.0   
[100] lazyeval_0.2.2              yaml_2.3.10                 phyclust_0.1-34            
[103] survival_3.8-3              scattermore_1.2             BiocVersion_3.19.1         
[106] crayon_1.5.3                TCGAbiolinksGUI.data_1.24.0 RcppAnnoy_0.0.22           
[109] RColorBrewer_1.1-3          tidyr_1.3.1                 progressr_0.15.1           
[112] tweenr_2.0.3                later_1.4.2                 ggridges_0.5.6             
[115] codetools_0.2-20            TCGAbiolinks_2.32.0         base64enc_0.1-3            
[118] GlobalOptions_0.1.2         profvis_0.4.0               Seurat_5.3.0               
[121] KEGGREST_1.44.1             Rtsne_0.17                  shape_1.4.6.1              
[124] limma_3.60.6                Rsamtools_2.20.0            filelock_1.0.3             
[127] foreign_0.8-90              pkgconfig_2.0.3             xml2_1.3.8                 
[130] spatstat.univar_3.1-4       maftools_2.20.0             GenomicRanges_1.56.2       
[133] IRanges_2.38.1              aplot_0.2.8                 spatstat.sparse_3.1-0      
[136] alabaster.base_1.4.2        ape_5.8-1                   viridisLite_0.4.2          
[139] xtable_1.8-4                fastcluster_1.3.0           plyr_1.8.9                 
[142] httr_1.4.7                  tools_4.4.1                 globals_0.18.0             
[145] SeuratObject_5.1.0          pkgbuild_1.4.8              htmlTable_2.4.3            
[148] checkmate_2.3.2             nlme_3.1-168                futile.logger_1.4.3        
[151] lambda.r_1.2.4              dbplyr_2.5.0                hdf5r_1.3.12               
[154] ExperimentHub_2.12.0        digest_0.6.37               Matrix_1.7-3               
[157] farver_2.1.2                tzdb_0.5.0                  reshape2_1.4.4             
[160] TrajectoryUtils_1.12.0      yulab.utils_0.2.0           viridis_0.6.5              
[163] rpart_4.1.24                glue_1.8.0                  cachem_1.1.0               
[166] BiocFileCache_2.12.0        polyclip_1.10-7             Hmisc_5.2-3                
[169] generics_0.1.4              proxyC_0.5.2                Biostrings_2.72.1          
[172] dynamicTreeCut_1.63-1       stats4_4.4.1                mvtnorm_1.3-3              
[175] parallelly_1.45.1           ConsensusClusterPlus_1.68.0 pkgload_1.4.0              
[178] statmod_1.5.0               R.cache_0.17.0              RcppHNSW_0.6.0             
[181] ScaledMatrix_1.12.0         pbapply_1.7-4               httr2_1.2.1                
[184] SummarizedExperiment_1.34.0 spam_2.11-1                 gson_0.1.0                 
[187] graphlayouts_1.2.2          gtools_3.9.5                preprocessCore_1.66.0      
[190] alabaster.se_1.4.1          GSVA_1.52.3                 gridExtra_2.3              
[193] shiny_1.11.1                GenomeInfoDbData_1.2.12     R.utils_2.13.0             
[196] rhdf5filters_1.16.0         memoise_2.0.1               rmarkdown_2.29             
[199] pheatmap_1.0.13             downloader_0.4.1            scales_1.4.0               
[202] R.methodsS3_1.8.2           future_1.67.0               gypsum_1.0.1               
[205] RANN_2.6.2                  spatstat.data_3.1-6         rstudioapi_0.17.1          
[208] cluster_2.1.8.1             spatstat.utils_3.1-5        hms_1.1.3                  
[211] fitdistrplus_1.2-4          cowplot_1.2.0               colorspace_2.1-1           
[214] rlang_1.1.6                 GenomeInfoDb_1.40.1         DelayedMatrixStats_1.26.0  
[217] sparseMatrixStats_1.16.0    dotCall64_1.2               ggforce_0.5.0              
[220] circlize_0.4.16             xfun_0.52                   alabaster.matrix_1.4.2     
[223] e1071_1.7-16                BisqueRNA_1.0.5             coda_0.19-4.1              
[226] TH.data_1.1-3               remotes_2.5.0               iterators_1.0.14           
[229] matrixStats_1.5.0           modeltools_0.2-24           abind_1.4-8                
[232] GOSemSim_2.30.2             tibble_3.3.0                libcoin_1.0-10             
[235] treeio_1.28.0               celldex_1.14.0              Rhdf5lib_1.26.0            
[238] ggplot2_3.5.2               readr_2.1.5                 futile.options_1.0.1       
[241] bitops_1.0-9                promises_1.3.3              scatterpie_0.2.5           
[244] RSQLite_2.4.2               qvalue_2.36.0               sandwich_3.1-1             
[247] proxy_0.4-27                fgsea_1.30.0                DelayedArray_0.30.1        
[250] GO.db_3.19.1                compiler_4.4.1              alabaster.ranges_1.4.2     
[253] prettyunits_1.2.0           beachmat_2.20.0             listenv_0.9.1              
[256] Rcpp_1.1.0                  DNAcopy_1.78.0              edgeR_4.2.2                
[259] AnnotationHub_3.12.0        BiocSingular_1.20.0         tensor_1.5.1               
[262] usethis_3.1.0               MASS_7.3-65                 progress_1.2.3             
[265] BiocParallel_1.38.0         spatstat.random_3.4-1       R6_2.6.1                   
[268] fastmap_1.2.0               multcomp_1.4-28             fastmatch_1.1-6            
[271] ROCR_1.0-11                 rsvd_1.0.5                  nnet_7.3-20                
[274] gtable_0.3.6                KernSmooth_2.23-26          miniUI_0.1.2               
[277] deldir_2.0-4                htmltools_0.5.8.1           RcppParallel_5.1.10        
[280] bit64_4.6.0-1               spatstat.explore_3.5-2      lifecycle_1.0.4            
[283] S7_0.2.0                    vctrs_0.6.5                 MuDataSeurat_0.0.1.0000    
[286] spatstat.geom_3.5-0         DOSE_3.30.5                 ggfun_0.2.0                
[289] sp_2.2-0                    sceasy_0.0.7                future.apply_1.20.0        
[292] pillar_1.11.0               magick_2.8.7                gplots_3.2.0               
[295] locfit_1.5-9.12             jsonlite_2.0.0              argparse_2.2.5             
[298] GetoptLong_1.0.5  

writeLines(capture.output(sessionInfo()), con = file.path(output_dir, "sessionInfo.txt"))
writeLines(capture.output(utils::sessionInfo()), con = file.path(output_dir, "base_sessionInfo.txt"))

message("Session information has been written to: ", normalizePath(output_dir))
