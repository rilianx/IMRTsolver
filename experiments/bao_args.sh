# solver arguments of the BAO experiments: final GS+HD+PTV objective and tuned ILS (experiments/run_final_ptv.sh)
E="--evals=eval_functions/hd/gs_ils_ptv_0.5.txt,eval_functions/hd/gs_oar_ptv_0.5.txt"
GS="--of=1 --sf=0 --targeted --min-delta=1e-5 --perturbation-size=4 --swap-candidates=11 --neighborhoods=aperture,intensity,swap --pr-neigh=0.2268,1.0,1.0 --climb-after=0.5 $E"
# CORT prostate (6 organs)
ECORT="--evals=eval_functions/cort/gs_ils_cortp.txt,eval_functions/cort/gs_oar_cortp.txt --w=1,1,1,1,5,5 --zmin=0,0,0,0,68,56 --zmax=45,45,30,30,68,60"
