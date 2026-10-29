package main

import (
	"errors"
	"flag"
	"fmt"
	"genomics/genomes"
	"genomics/outgroup"
	"genomics/utils"
	"log"
)

/*
These are the genomes in the alignment:

	0: Wuhan-Hu-1
	1: BANAL-20-52
	2: RaTG13
	3: RpuRB21065
*/
type Bitmap uint64

func (b Bitmap) CountBits() int {
	var ret int
	for i := 0; i < 4; i++ {
		if b&(1<<i) != 0 {
			ret++
		}
	}
	return ret
}

func getAlignments(g *genomes.Genomes, pos int) ([4]Bitmap, error) {
	var ret [4]Bitmap
	for i, nt := range []byte("GATC") {
		var val Bitmap
		for j := 0; j < g.NumGenomes(); j++ {
			have := g.Nts[j][pos]
			if !utils.IsRegularNt(have) {
				return ret, errors.New("Gap")
			}
			if g.Nts[j][pos] == nt {
				val |= 1 << j
			}
		}
		ret[i] = val
	}

	return ret, nil
}

func search(needle Bitmap, haystack [4]Bitmap) bool {
	for _, bm := range haystack {
		if needle == bm {
			return true
		}
	}
	return false
}

func scan(g *genomes.Genomes, ref int) {
	prox := outgroup.FindNumClosest(g, ref,
		22876, 1, 50, 2, outgroup.KEEP_BEST)
	for _, p := range prox {
		fmt.Printf("%s: %d differences in %d window\n",
			g.Names[p.Which], p.Differences, p.Window)
	}
}

func makePlots(g *genomes.Genomes, contig int, sOnly bool) {
	plots := []struct {
		fname   string
		color   string
		matches int
		bm      Bitmap
	}{
		{"wh1-rat", "red", 0, 0b0101},
		{"wh1-b52", "red", 0, 0b0011},
		{"wh1-rpu", "red", 0, 0b1001},
		{"b52-rpu", "red", 0, 0b1010},
		{"rat-rpu", "red", 0, 0b1100},
		{"rat-b52", "red", 0, 0b0110},
		{"no-wh1", "purple", 0, 0b1110},
		{"no-rat", "purple", 0, 0b1101},
		{"no-b62", "purple", 0, 0b1011},
		{"no-rpu", "purple", 0, 0b0111},
		{"wh1-only", "#247b20", 0, 0b0001},
		{"b52-only", "#247b20", 0, 0b0010},
		{"rat-only", "#247b20", 0, 0b0100},
		{"rpu-only", "#247b20", 0, 0b1000},
		{"all", "blue", 0, 0b1111},
	}

	var start, end int
	if sOnly {
		orf, err := g.Orfs.Find("S")
		if err != nil {
			log.Fatal(err)
		}
		start, end = orf.Start, orf.End
	} else {
		start, end = 0, g.Length()
	}

	for i, _ := range plots {
		plot := &plots[i]
		fd, fp := utils.WriteFile(plot.fname)
		counter := 0
		for i := start; i < end; i++ {
			a, err := getAlignments(g, i)
			if err != nil {
				continue
			}
			/*
				fmt.Printf("%d: %04b %04b %04b %04b\n", i,
					a[0], a[1], a[2], a[3])
			*/
			matched := false
			for _, alignment := range a {
				if alignment == plot.bm {
					counter++
					matched = true
					if counter == contig {
						plot.matches++
						for j := i - contig; j < i; j++ {
							fmt.Fprintf(fp, "%d 1\n", j+1)
						}
					} else if counter > contig {
						fmt.Fprintf(fp, "%d 1\n", i+1)
					}
				}
			}
			if !matched {
				counter = 0
			}
		}
		utils.Close(fp, fd)
		fmt.Printf("Wrote %s\n", plot.fname)
	}

	fd, fp := utils.WriteFile("plot.gpi")
	defer utils.Close(fp, fd)

	fmt.Fprintf(fp, `set term pngcairo size 3000, 100
set format y ""
set xrange [%d:%d]

`, start, end)
	for _, plot := range plots {
		if plot.matches > 0 {
			fmt.Fprintf(fp, `set output "%s.png"
plot "%s" with impulses lc rgb "%s"
`, plot.fname, plot.fname, plot.color)
		}
	}
	fmt.Printf("Wrote plot.gpi\n")
}

func main() {
	var (
		sOnly  bool
		contig int
	)

	flag.BoolVar(&sOnly, "S", false, "S only")
	flag.IntVar(&contig, "contig", 4, "Contiguity")
	flag.Parse()

	g := genomes.LoadGenomes("../fasta/realigned.fasta",
		"../fasta/WH1.orfs", false)
	makePlots(g, contig, sOnly)
}
