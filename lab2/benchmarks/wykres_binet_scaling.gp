# Zlozonosc Bineta oraz testu Freivaldsa.

set terminal svg enhanced size 1600,950 font "Arial,17"
set encoding utf8

set grid xtics ytics
set border 3 lw 1.2
set tics nomirror
set key outside right center spacing 1.3

set style line 1 lc rgb "#2563EB" lw 3 pt 7 ps 1.2
set style line 2 lc rgb "#EA580C" lw 3 pt 5 ps 1.2
set style line 3 lc rgb "#059669" lw 3 pt 9 ps 1.2
set style line 4 lc rgb "#9333EA" lw 2.5 pt 11 ps 1.1
set style line 5 lc rgb "#64748B" lw 2 dt 2
set style line 6 lc rgb "#DC2626" lw 2 dt 2

# ==========================================
# 1. PELNA KONTROLA O(n^3) I FREIVALDS O(n^2)
# ==========================================

set output "plots/10_freivalds_czas.svg"
set multiplot layout 1,2 title "Sprawdzenie wyniku: pelne mnozenie i Freivalds"

set xlabel "Rozmiar macierzy n"
set xrange [0:2100]
set xtics (256,512,1024,1536,2000)
set yrange [0:*]
set format y "%.1f"
set ylabel "Czas sprawdzenia [s]"

set title "Odwracanie"
plot \
  "plot_freivalds_inverse.dat" using 1:($1>=32 ? $2 : 1/0) with lines ls 1 title "A(A^{-1}) pelne, O(n^3)", \
  "plot_freivalds_inverse.dat" using 1:($1>=32 ? $3 : 1/0) with lines ls 3 title "Freivalds, O(n^2)"

set title "Faktoryzacja LU"
plot \
  "plot_freivalds_lu.dat" using 1:($1>=32 ? $2 : 1/0) with lines ls 1 title "LU pelne, O(n^3)", \
  "plot_freivalds_lu.dat" using 1:($1>=32 ? $3 : 1/0) with lines ls 3 title "Freivalds, O(n^2)"

unset multiplot
unset output

# ==========================================
# 2. NACHYLENIE NA SKALI LOGARYTMICZNEJ
# ==========================================

set output "plots/11_zlozonosc_log.svg"
set logscale x 10
set logscale y 10
set format x "%g"
set format y "10^{%T}"
set xrange [64:2300]
set yrange [0.001:200]
set xtics (64,128,256,512,1024,2000)
unset mxtics
unset mytics

set xlabel "Rozmiar macierzy n"
set ylabel "Czas [s]"
set multiplot layout 1,2 title "Czy czas rosnie jak n^2 czy jak n^3?"

set title "Odwracanie Bineta"
plot \
  "plot_complexity_inverse.dat" using 1:($1>=64 ? $2 : 1/0) with lines ls 1 title "algorytm", \
  "plot_complexity_inverse.dat" using 1:($1>=64 ? $5 : 1/0) with lines ls 6 title "n^3", \
  "plot_complexity_inverse.dat" using 1:($1>=64 ? $4 : 1/0) with lines ls 2 title "gdyby algorytm byl n^2", \
  "plot_complexity_inverse.dat" using 1:($1>=64 ? $3 : 1/0) with lines ls 3 title "Freivalds", \
  "plot_complexity_inverse.dat" using 1:($1>=64 ? $6 : 1/0) with lines ls 5 title "n^2 dla Freivaldsa"

set title "LU Bineta"
plot \
  "plot_complexity_lu.dat" using 1:($1>=64 ? $2 : 1/0) with lines ls 1 title "algorytm", \
  "plot_complexity_lu.dat" using 1:($1>=64 ? $5 : 1/0) with lines ls 6 title "n^3", \
  "plot_complexity_lu.dat" using 1:($1>=64 ? $4 : 1/0) with lines ls 2 title "gdyby algorytm byl n^2", \
  "plot_complexity_lu.dat" using 1:($1>=64 ? $3 : 1/0) with lines ls 3 title "Freivalds", \
  "plot_complexity_lu.dat" using 1:($1>=64 ? $6 : 1/0) with lines ls 5 title "n^2 dla Freivaldsa"

unset multiplot
unset output
unset logscale x
unset logscale y

# ==========================================
# 3. BINET, STRASSEN I LADERMAN
# ==========================================

set output "plots/12_porownanie_algorytmow.svg"
set format x "%g"
set format y "%.0f"
set xrange [100:1050]
set yrange [0:*]
set xtics (128,256,384,512,768,1000)
set xlabel "Rozmiar macierzy n"
set ylabel "Czas algorytmu [s]"
set multiplot layout 1,2 title "Czas algorytmu przy cutoff = 32"

set title "Odwracanie"
plot \
  "plot_compare_inverse.dat" using 1:2 with linespoints ls 3 title "Binet", \
  "plot_compare_inverse.dat" using 1:3 with linespoints ls 1 title "Strassen", \
  "plot_compare_inverse.dat" using 1:4 with linespoints ls 2 title "Laderman"

set title "Faktoryzacja LU"
plot \
  "plot_compare_lu.dat" using 1:2 with linespoints ls 3 title "Binet", \
  "plot_compare_lu.dat" using 1:3 with linespoints ls 1 title "Strassen", \
  "plot_compare_lu.dat" using 1:4 with linespoints ls 4 title "Strassen, uklady trojkatne"

unset multiplot
unset output

set terminal pngcairo size 1600,950 enhanced font "Arial,17"

set output "plots/10_freivalds_czas.png"
set xrange [0:2100]
set xtics (256,512,1024,1536,2000)
set format y "%.1f"
set ylabel "Czas sprawdzenia [s]"
set multiplot layout 1,2 title "Sprawdzenie wyniku: pelne mnozenie i Freivalds"
set title "Odwracanie"
plot \
  "plot_freivalds_inverse.dat" using 1:($1>=32 ? $2 : 1/0) with lines ls 1 title "A(A^{-1}) pelne, O(n^3)", \
  "plot_freivalds_inverse.dat" using 1:($1>=32 ? $3 : 1/0) with lines ls 3 title "Freivalds, O(n^2)"
set title "Faktoryzacja LU"
plot \
  "plot_freivalds_lu.dat" using 1:($1>=32 ? $2 : 1/0) with lines ls 1 title "LU pelne, O(n^3)", \
  "plot_freivalds_lu.dat" using 1:($1>=32 ? $3 : 1/0) with lines ls 3 title "Freivalds, O(n^2)"
unset multiplot
unset output

set output "plots/11_zlozonosc_log.png"
set logscale x 10
set logscale y 10
set format x "%g"
set format y "10^{%T}"
set xrange [64:2300]
set yrange [0.001:200]
set xtics (64,128,256,512,1024,2000)
set ylabel "Czas [s]"
set multiplot layout 1,2 title "Czy czas rosnie jak n^2 czy jak n^3?"
set title "Odwracanie Bineta"
plot \
  "plot_complexity_inverse.dat" using 1:($1>=64 ? $2 : 1/0) with lines ls 1 title "algorytm", \
  "plot_complexity_inverse.dat" using 1:($1>=64 ? $5 : 1/0) with lines ls 6 title "n^3", \
  "plot_complexity_inverse.dat" using 1:($1>=64 ? $4 : 1/0) with lines ls 2 title "gdyby algorytm byl n^2", \
  "plot_complexity_inverse.dat" using 1:($1>=64 ? $3 : 1/0) with lines ls 3 title "Freivalds", \
  "plot_complexity_inverse.dat" using 1:($1>=64 ? $6 : 1/0) with lines ls 5 title "n^2 dla Freivaldsa"
set title "LU Bineta"
plot \
  "plot_complexity_lu.dat" using 1:($1>=64 ? $2 : 1/0) with lines ls 1 title "algorytm", \
  "plot_complexity_lu.dat" using 1:($1>=64 ? $5 : 1/0) with lines ls 6 title "n^3", \
  "plot_complexity_lu.dat" using 1:($1>=64 ? $4 : 1/0) with lines ls 2 title "gdyby algorytm byl n^2", \
  "plot_complexity_lu.dat" using 1:($1>=64 ? $3 : 1/0) with lines ls 3 title "Freivalds", \
  "plot_complexity_lu.dat" using 1:($1>=64 ? $6 : 1/0) with lines ls 5 title "n^2 dla Freivaldsa"
unset multiplot
unset output
unset logscale

set output "plots/12_porownanie_algorytmow.png"
set format x "%g"
set format y "%.0f"
set xrange [100:1050]
set yrange [0:*]
set xtics (128,256,384,512,768,1000)
set ylabel "Czas algorytmu [s]"
set multiplot layout 1,2 title "Czas algorytmu przy cutoff = 32"
set title "Odwracanie"
plot \
  "plot_compare_inverse.dat" using 1:2 with linespoints ls 3 title "Binet", \
  "plot_compare_inverse.dat" using 1:3 with linespoints ls 1 title "Strassen", \
  "plot_compare_inverse.dat" using 1:4 with linespoints ls 2 title "Laderman"
set title "Faktoryzacja LU"
plot \
  "plot_compare_lu.dat" using 1:2 with linespoints ls 3 title "Binet", \
  "plot_compare_lu.dat" using 1:3 with linespoints ls 1 title "Strassen", \
  "plot_compare_lu.dat" using 1:4 with linespoints ls 4 title "Strassen, uklady trojkatne"
unset multiplot
unset output
