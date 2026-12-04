import std/[os, strutils]

import ../../binet/binet
import ../../reverse_binet/inverse
import ../../lu_binet/lu


# Parametry: tryb, rozmiar, cutoff.
if paramCount() != 3:
  raise newException(ValueError,
    "Uzycie: mem_binet.exe TRYB N CUTOFF")

let mode = paramStr(1)
let n = parseInt(paramStr(2))
let cutoff = parseInt(paramStr(3))

if n < 1 or cutoff < 1:
  raise newException(ValueError, "Niepoprawne parametry")


# Ta sama macierz co w pomiarach Strassena i Ladermana.
var a = newSeq[float64](n * n)
let offDiagonal = 0.01 / float64(n)

for i in 0..<n:
  for j in 0..<n:
    a[i * n + j] = (if i == j: 0.8 else: offDiagonal)


case mode

of "inverse":
  var s: Stats
  let x = inverseBinet(a, n, cutoff, s)

  echo "Inverse Binet n=", n
  echo "Kontrola: ", x[0]
  echo "FLOP: ", flops(s)

of "lu":
  var s: Stats
  let decomposition = luBinet(a, n, cutoff, s)

  echo "LU Binet n=", n
  echo "Kontrola: ", decomposition.l[0]
  echo "FLOP: ", flops(s)

else:
  raise newException(ValueError, "Nieznany tryb")


# Dajemy PowerShellowi czas na odczyt pamieci.
sleep(100)
