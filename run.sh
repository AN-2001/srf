#!/bin/bash

ulimit -s unlimited
./srf
magick out.ppm out.png
cd ./artifacts
ffmpeg -y -framerate 30 -start_number 34 -i out%03d.ppm -c:v libx264 -pix_fmt yuv420p output.mp4
