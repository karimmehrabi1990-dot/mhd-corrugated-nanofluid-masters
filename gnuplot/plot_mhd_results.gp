# Publication Gnuplot script: Hartmann damping of Nu_avg and corrugated cavity isotherms
set terminal pngcairo size 1200,480 enhanced font 'Sans,11'
set output 'results/mhd_triangular_diagnostics.png'
set multiplot layout 1,2 title 'MHD Nanofluid Convection in Corrugated Isosceles Triangular Enclosure'

set datafile separator ','
set title 'Average Nusselt Number vs. Hartmann Number (Ra = 10^5)'
set xlabel 'Hartmann Number Ha'
set ylabel 'Average Nusselt Number Nu_{avg}'
set grid
set arrow from 50, graph 0 to 50, graph 1 nohead dt 2 lw 1.5 lc rgb '#cc3333'
set label 'Ha ~ 50 suppression threshold' at 52, graph 0.85 tc rgb '#cc3333'
plot 'results/mhd_ha_sweep.csv' using 4:($2==0.00 && $3==0.04 ? $5 : 1/0) every ::1 with linespoints lw 2 pt 7 title 'Flat wall (A=0, {/Symbol f}=4%)',      'results/mhd_ha_sweep.csv' using 4:($2==0.06 && $3==0.04 ? $5 : 1/0) every ::1 with linespoints lw 2 pt 5 title 'Corrugated (A=0.06, {/Symbol f}=4%)'

set datafile separator whitespace
unset arrow
unset label
set title 'Dimensionless Isotherms {/Symbol q}(x, y) at Ha=50, A=0.06, {/Symbol f}=4%'
set xlabel 'x / L'
set ylabel 'y / L'
set pm3d map
set palette rgbformulae 33,13,10
splot 'results/field_ha50.dat' using 1:2:5 notitle

unset multiplot
