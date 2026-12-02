cd /home/user/IMRTsolver
C="--maxeval=10000 --evals=eval_functions/gs_ils76.txt,eval_functions/gs_oar76.txt --of=1"
GS="$C --sf=0 --targeted --neighborhoods=swap,aperture,intensity --min-delta=1e-5 --pr-neigh=1.0,0.2268,1.0 --perturbation-size=4 --swap-candidates=11"
F="$C --sf=2 --min-delta=1e-5 --pr-neigh=0.2755,1.0 --perturbation-size=3 --w=1,1,8.0863 --zmin=0,0,76.9043 --zmax=65.7403,62.7076,77.3807"
python3 experiments/campaign.py run test_gs_cerr experiments/cerr14.txt 1-10 -j 4 -- $GS
python3 experiments/campaign.py run test_f_cerr experiments/cerr14.txt 1-10 -j 4 -- $F
python3 experiments/campaign.py run test_gs_trt experiments/trt_test50.txt 1-5 -j 4 -- $GS
python3 experiments/campaign.py run test_f_trt experiments/trt_test50.txt 1-5 -j 4 -- $F
rm -rf output
