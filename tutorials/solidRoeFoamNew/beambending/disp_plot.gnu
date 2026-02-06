set terminal png 
set output "displacement.png"

emptysides50x3 = "postProcessing/0/solidPointDisplacement_displacement_prop.dat"
fullsides50x3 = "../beambending_50x3_c4000CFL03/postProcessing/0/solidPointDisplacement_displacement_prop.dat"


set xlabel "Time [s]"
set ylabel "displacement"
set grid
plot emptysides50x3 using 1:3 with lines lw 1.5 title "displacement-emptysides",\
     fullsides50x3 using 1:3 with lines lw 1.5 title "displacement",\

