#!/bin/sh

for n in 32 64 128
do
     ./Castro3d.gnu.MPI.ex inputs amr.n_cell="$n $n $((n / 4))" amr.plot_file="n${n}_plt" | grep "L-inf" > converge_$n.out
done
