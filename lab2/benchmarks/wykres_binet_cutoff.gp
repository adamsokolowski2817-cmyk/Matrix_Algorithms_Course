# Czas Bineta: cutoff = 1 oraz cutoff = 32.

set terminal svg enhanced size 1600,950 font "Arial,17"
set encoding utf8

set grid xtics ytics
set border 3 lw 1.2
set tics nomirror
set key outside right center spacing 1.4

set style line 1 lc rgb "#2563EB" lw 3 pt 7 ps 1.3
set style line 3 lc rgb "#059669" lw 3 pt 9 ps 1.3

set xlabel "Rozmiar macierzy n"
set xrange [0:2100]
set xtics (1,256,512,768,1024,1536,2000)

set yrange [0:*]
set format y "%.0f"
set ylabel "Czas wykonania [s]"

set output "plots/09_binet_cutoff_czas.svg"
set multiplot layout 1,2 title "Binet: cutoff = 1 i cutoff = 32"

set title "Odwracanie macierzy"
plot \
  "plot_binet_cutoff.dat" using 1:2 with linespoints ls 1 title "cutoff = 1", \
  "plot_binet_cutoff.dat" using 1:4 with linespoints ls 3 title "cutoff = 32"

set title "Faktoryzacja LU"
plot \
  "plot_binet_cutoff.dat" using 1:3 with linespoints ls 1 title "cutoff = 1", \
  "plot_binet_cutoff.dat" using 1:5 with linespoints ls 3 title "cutoff = 32"

unset multiplot
unset output

set terminal pngcairo size 1600,950 enhanced font "Arial,17"
set output "plots/09_binet_cutoff_czas.png"
set multiplot layout 1,2 title "Binet: cutoff = 1 i cutoff = 32"

set title "Odwracanie macierzy"
plot \
  "plot_binet_cutoff.dat" using 1:2 with linespoints ls 1 title "cutoff = 1", \
  "plot_binet_cutoff.dat" using 1:4 with linespoints ls 3 title "cutoff = 32"

set title "Faktoryzacja LU"
plot \
  "plot_binet_cutoff.dat" using 1:3 with linespoints ls 1 title "cutoff = 1", \
  "plot_binet_cutoff.dat" using 1:5 with linespoints ls 3 title "cutoff = 32"

unset multiplot
unset output
