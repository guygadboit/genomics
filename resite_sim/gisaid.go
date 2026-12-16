package main

import (
	"fmt"
	"genomics/database"
	"genomics/genomes"
)

func CheckGISAID() {
	ref := genomes.LoadGenomes("../fasta/WH1.fasta",
		"../fasta/WH1.orfs", false)
	db := database.NewDatabase()
	fmt.Println("Database loaded")
	var (
		number int
		total  float64
	)
	db.Filter(nil, func(r *database.Record) bool {
		g, err := db.Reconstruct(r.Id, ref, "GISAID", false)
		if err != nil {
			return true
		}
		count, _, _, _, _, _ := FindRestrictionMap(g)
		total += float64(count)
		number++
		return true
	})
	fmt.Printf("Average segments: %f\n", total/float64(number))
}
