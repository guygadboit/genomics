#!/usr/bin/bash
rm -f *.png
gnuplot plot.gpi
gnuplot plot_recca.gpi
convert \
	recca.png \
	rat-recca.png \
	all.png \
	no-rpu.png \
	no-b62.png \
	no-rat.png \
	no-wh1.png \
	wh1-only.png \
	b52-only.png \
	rat-only.png \
	rpu-only.png \
	wh1-b52.png \
	rat-rpu.png \
	wh1-rpu.png \
	rat-b52.png \
	wh1-rat.png \
	b52-rpu.png \
-append combined.png

display combined.png
