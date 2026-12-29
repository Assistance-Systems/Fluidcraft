#!/bin/bash
# Fine-mesh comparison of five roof-light cases. Run from the repository root, after
#   cargo build --release -p fluidcraft-api --example taxi_roof
# Cells: 2.5 cm on the car, 6 mm on the light, domain 19 m behind the car. GPU=1 uses the GPU.
set -e
B=target/release/examples/taxi_roof
S=${STEPS:-800}
mkdir -p /tmp/taxi-stl runs
for n in none across across_wedge along along_tear2; do gunzip -c examples/taxi-roof/stl/car_$n.stl.gz > /tmp/taxi-stl/car_$n.stl; done
export SAFE=1 DOWN=19
run() { [ -f runs/$1/reports.json ] || $B /tmp/taxi-stl/car_$1.stl $1 $S 0.4 0.025 0.00625 2.45 $2 > runs/$1.log 2>&1; }
run none nolight
run across light
run along light
run across_wedge light
run along_tear2 light
