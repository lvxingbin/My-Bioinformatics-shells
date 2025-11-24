import pandas as pd
import os,sys
import scipy.stats as stats
import subprocess
import optimized_script 
#路径，参考，数据
optimized_script.run_rna_seq()
optimized_script.run_ATAC_seq()
optimized_script.run_cuffdiff()
optimized_script.cuffdiffget()
optimized_script.run_cuffnorm()
optimized_script.pearson_py()
optimized_script.cuffdiffget()
optimized_script.promoter()
optimized_script.annotation()






























































































