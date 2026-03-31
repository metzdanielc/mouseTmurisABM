EXAMPLE USAGE (Windows command prompt)
cd "C:\exdir\single dose simulations"

"C:\Program Files\R\R-4.5.1\bin\Rscript.exe" 0ABM-cluster-parameter_grid-2.R output=grid.csv init_worm_burden=15,50,200 Th2_bias_variance=0.001,0.01,0.09 ntick=150 init_inf=200 Npop=200 K=200 I21=95 c2=35 C2=1 im_mort_larvae=2000 im_mort_adult=5000

"C:\Program Files\R\R-4.5.1\bin\Rscript.exe" ABM-mouse-Tmuris-CPP-parallel_multithreading-command_line-singleDose.R grid=grid.csv x=init_worm_burden y=Th2_bias_variance cores=4 reps=1