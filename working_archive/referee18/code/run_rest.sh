#!/bin/sh
# Sequential driver (one heavy process at a time). Run from referee18/code.
set -e
L=../logs
echo "start $(date)" > $L/run_rest.out
python mcheck_exhaustive.py 2 500 1000 1 > $L/run_p2.out 2>&1
python mcheck_exhaustive.py 3 1535 1000 1 > $L/run_p3.out 2>&1
python mcheck_exhaustive.py 5 639 6000 1 > $L/run_p5.out 2>&1
python mcheck_exhaustive.py 7 447 22000 1 > $L/run_p7.out 2>&1
python mcheck_exhaustive.py 11 351 80000 1 > $L/run_p11.out 2>&1
echo "exhaustive p<=11 done $(date)" >> $L/run_rest.out
python crosscheck_matching.py > $L/run_crosscheck.out 2>&1
echo "crosscheck done $(date)" >> $L/run_rest.out
python orders.py > $L/run_orders.out 2>&1
echo "orders done $(date)" >> $L/run_rest.out
python p19_probe.py > $L/run_p19probe.out 2>&1
echo "p19 probe done $(date)" >> $L/run_rest.out
python mcheck_random.py 12345 900 > $L/run_random.out 2>&1
echo "random done $(date)" >> $L/run_rest.out
python peel.py 7 600 > $L/run_peel.out 2>&1
echo "peel done $(date)" >> $L/run_rest.out
