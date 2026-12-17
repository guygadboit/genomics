package main

import (
	"fmt"
	"genomics/database"
	"genomics/genomes"
	"math/rand"
	"time"
)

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

		name := fmt.Sprintf("%s %s",
			r.GisaidAccession, r.CollectionDate.Format(time.DateOnly))
		count, exact := ShowMap(g, name)
		total += float64(count)
		number++
		if exact {
			numExact++
		}
	}

	fmt.Printf(`
Average segments: %f
Number matching DEFUSE: %d/%d (%f)
`, total/float64(number), numExact, numSamples,
		float64(numExact)/float64(numSamples))
}
