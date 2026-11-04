package main

import (
	"fmt"
	"genomics/genomes"
	"genomics/outgroup"
)

func breakpoints(g *genomes.Genomes, which int) []int {
	ret := make([]int, g.Length())
	prev := -1
	outgroup.FindRecCA(g, which, 1, 50, 1, false,
		func(pos int, prox outgroup.Proximity) {
			if prox.Which != prev {
				if prev != -1 {
					ret[pos]++
				}
				prev = prox.Which
			}
		})
	return ret
}

func main() {
	g := genomes.LoadGenomes("../fasta/HassaninPlusPlus.fasta",
		"../fasta/WH1.orfs", false)

	results := make([]int, g.Length())

	for i := 0; i < g.NumGenomes(); i++ {
		fmt.Printf("Looking in %d/%d\n", i, g.NumGenomes())
		bps := breakpoints(g, i)
		for j := 0; j < len(results); j++ {
			results[j] += bps[j]
		}
	}

	for pos, count := range results {
		fmt.Printf("%d %d\n", pos, count)
	}
}
