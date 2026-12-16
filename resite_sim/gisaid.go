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
	db.Filter(nil, func(r *database.Record) bool {
		g, err := db.Reconstruct(r.Id, ref, "GISAID", false)
		if err != nil {
			return true
		}
		ShowMap(g, r.GisaidAccession)
		return true
	})
}
