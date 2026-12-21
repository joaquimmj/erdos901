g++ -O2 -march=native -o gen gen.cpp; export FF_TMP=/tmp/ff
python3 drv.py 14 53 58 cIQPLDE 0; python3 drv.py 14 53 58 cPLDE 1; python3 drv.py 14 53 58 cIQP 0; python3 drv.py 14 53 58 cIQPL 1 ; python3 drv.py 14 53 58 cIQPD 1; python3 drv.py 14 53 58 cIQPE 1
for v in 16 13 15 17; do case $v in 16) K=45;; 13) K=54;; 15) K=46;; 17) K=40;; esac; python3 drv.py $v $K 60 cIQPLDE 0; done
