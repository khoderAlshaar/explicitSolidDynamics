set terminal png 
set output "L2_residuals_side_by_side.png"

stressFile = "log.solidRoeFoam.analyzed/custom02_addrhoutoresiduals"
momentumFile = "log.solidRoeFoam.analyzed/residuals"

set multiplot layout 1,2

set xlabel "Time [s]"
set ylabel "Stress L2 residual"
set grid
set xrange [0.001:]
set logscale y
set format y '%.0e'

plot stressFile using 1:2 with lines lw 1.5 title "Stress L2 residual"

set xlabel "Time [s]"
set ylabel "Linear momentum L2 residual"
set grid
plot momentumFile using 1:2 with lines lw 1.5 title "Momentum L2 residual"

unset multiplot
