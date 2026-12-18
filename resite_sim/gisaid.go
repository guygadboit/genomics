package main

import (
	"fmt"
	"genomics/database"
	"genomics/genomes"
	"genomics/utils"
	"math/rand"
)

// Faster than mutations.CountMutations because doesn't care about silent
// or not
func countMuts(g *genomes.Genomes) int {
	var ret int
	for i := 0; i < g.Length(); i++ {
		if g.Nts[0][i] != g.Nts[1][i] {
			ret++
		}
	}
	return ret
}

func CheckGISAID(numSamples int) {
	ref := genomes.LoadGenomes("../fasta/WH1.fasta",
		"../fasta/WH1.orfs", false)
	db := database.NewDatabase()
	fmt.Println("Database loaded")
	var (
		number   int
		total    float64
		numExact int
	)

	ran := rand.New(rand.NewSource(42))

	// Maps number of muts to number of DEFUSE successes
	successes := make(map[int]int)

	for i := 0; i < numSamples; i++ {
		id := db.RandomId(ran)
		r := db.Get(id)

		if r.DeletionsCount() > 5 {
			continue
		}

		g, err := db.Reconstruct(id, ref, "GISAID", false)
		if err != nil {
			continue
		}

		if g.CountNs(0) > 5 {
			continue
		}

		count, maxLength, unique, _, _, _ := FindRestrictionMap(g)
		exact := unique && count == 6 && maxLength < 8000
		numMuts := countMuts(g)

		total += float64(count)
		number++
		if exact {
			numExact++
			successes[numMuts]++
		}
		if i%100 == 0 {
			fmt.Printf("%d/%d\n", i, numSamples)
		}
	}

	fmt.Printf(`
Average segments: %f
Number matching DEFUSE: %d/%d (%f)
`, total/float64(number), numExact, numSamples,
		float64(numExact)/float64(numSamples))

	type result struct {
		numMuts, numSuccesses int
	}
	results := make([]result, 0, len(successes))
	for k, v := range successes {
		results = append(results, result{k, v})
	}
	utils.SortByKey(results, false, func(r result) int {
		return r.numMuts
	})
	for _, r := range results {
		fmt.Printf("%d %d\n", r.numMuts, r.numSuccesses)
	}
}
