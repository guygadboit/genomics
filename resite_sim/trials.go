package main

import (
	"bufio"
	"flag"
	"fmt"
	"genomics/genomes"
	"genomics/hotspots"
	"genomics/mutations"
	"io"
	"log"
	"os"
	"sync"
)

type TrialResult interface {
	Write(w io.Writer)
}

type Trial interface {
	WriteHeadings(w io.Writer)
	Run(genome *genomes.Genomes, numMuts int, results chan interface{})
}

func loadGenomes(fnames []string) []*genomes.Genomes {
	g := make([]*genomes.Genomes, len(fnames))
	for i := 0; i < len(fnames); i++ {
		g[i] = genomes.LoadGenomes(
			"../fasta/"+fnames[i]+".fasta",
			"../fasta/"+fnames[i]+".orfs",
			false)
	}
	return g
}

func findNucDistro(g []*genomes.Genomes) *mutations.NucDistro {
	nd := mutations.NewNucDistro(nil, mutations.NT_ALPHABET)
	for i := 0; i < len(g); i++ {
		nd.Count(mutations.NewGenomeIterator(g[i]))
	}
	return nd
}

/*
Return an array of ints for how many muts to apply, which is either numMuts for
everything, or the number of silent muts there are between each genome and WH1.
*/
func findMutsPerGenome(fnames []string, numMuts int) []int {
	mutsPerGenome := make([]int, len(fnames))

	for i := 0; i < len(fnames); i++ {
		if numMuts != 0 {
			mutsPerGenome[i] = numMuts
		} else {
			g := genomes.LoadGenomes(fmt.Sprintf("WH1-%s.fasta",
				fnames[i]), "../fasta/WH1.orfs", false)
			mutsPerGenome[i], _ = mutations.CountMutations(g)
		}
	}

	return mutsPerGenome
}

func writeParams(w io.Writer, nTrials, nMuts, nEdits int) {
	fmt.Fprintf(w, "# Trials: %d Muts: %d (0 means auto) Edits: %d\n",
		nTrials, nMuts, nEdits)
}

func showOrgMaps(genomes []*genomes.Genomes) {
	f, err := os.Create("restriction_maps.txt")
	if err != nil {
		log.Fatal(err)
	}
	defer f.Close()

	w := bufio.NewWriter(f)
	for _, g := range genomes {
		_, _, _, _, sites, _ := FindRestrictionMap(g)
		fmt.Fprintf(w, "%s: [", g.Names[0])
		for i, site := range sites {
			fmt.Fprintf(w, "%d", site)
			if i < len(sites)-1 {
				fmt.Fprintf(w, ",")
			} else {
				fmt.Fprintf(w, "]\n")
			}
		}
	}
	w.Flush()
	fmt.Println("Wrote restriction_maps.txt")
}

func CalcOR(g *genomes.Genomes) float64 {
	ct := hotspots.CalculateCT(g)
	return ct.CalcOR()
}

func ShowMap(g *genomes.Genomes, name string) (int, bool) {
	var exact bool
	typeNames := []string{"BsaI", "BsmBI"}

	fmt.Printf("%s: ", name)
	count, maxLength, unique, _,
		positions, types := FindRestrictionMap(g)
	var sticky string
	if unique {
		sticky = "unique sticky ends"
	} else {
		sticky = "non-unique sticky ends"
	}
	fmt.Printf("%d segments; max len is %d; %s; positions: ",
		count, maxLength, sticky)
	for i, pos := range positions {
		fmt.Printf("%d (%s), ", pos+1, typeNames[types[i]-1])
	}
	if unique && count == 6 && maxLength < 8000 {
		fmt.Printf("OK Exact")
		exact = true
	} else if unique && count >= 5 && count <= 8 && maxLength < 8000 {
		fmt.Printf("OK")
	}
	fmt.Printf("\n")
	return count, exact
}

func ShowMaps(fnames []string) {
	var totalSites, totalGenomes int

	for _, arg := range flag.Args() {
		gs := genomes.LoadUnaligned(arg, "", false)
		for i := 0; i < len(gs); i++ {
			g := gs[i]
			count, _ := ShowMap(g, g.Names[0])

			totalSites += count - 1
			totalGenomes++
		}
	}
	meanSites := float64(totalSites) / float64(totalGenomes)
	fmt.Printf("Mean number of sites: %.02f\n", meanSites)
}

func main() {
	var (
		nTrials, nMuts, nThreads, nEdits int
		test, countSites                 bool
		trialType                        string
		testRecombo                      bool
		orgMaps                          bool
		resultsName                      string
		showMaps                         bool
		gisaid                           bool
	)

	flag.IntVar(&nTrials, "n", 10000, "Number of trials")
	flag.IntVar(&nMuts, "m", 0, "Number of mutations (0 means auto)")
	flag.IntVar(&nThreads, "p", 1, "Number of threads")
	flag.BoolVar(&test, "t", false, "Just do some self-tests")
	flag.BoolVar(&countSites, "c", false, "Count mutations per site etc.")
	flag.StringVar(&trialType, "trial", "spacing", "Which trials to run")
	flag.IntVar(&nEdits, "edits", 3, "Number of sites to move")
	flag.BoolVar(&testRecombo, "recombo", false, "Try to detect "+
		"tampering based on recombination")
	flag.BoolVar(&orgMaps, "maps", false, "Show restriction maps before "+
		"any simulated mutation")
	flag.StringVar(&resultsName, "o", "results.txt", "Output filename")
	flag.BoolVar(&showMaps, "show", false, "Just show maps of genomes")
	flag.BoolVar(&gisaid, "gisaid", false, "Count segments in GISAID data")
	flag.Parse()

	if test {
		Test()
		return
	}

	if gisaid {
		CheckGISAID(32000)
		return
	}

	if showMaps {
		ShowMaps(flag.Args())
		return
	}

	if testRecombo {
		var c Classifier
		c.Init()
		// c.ExploreNeighbours()
		c.ExploreMissingSites()
		// CountCombinations(sites)
		// c.Trial(1000)
		return
	}

	fnames := []string{
		"RpYN06",
		"BtSY2",
		"BANAL-20-236",
		"BANAL-20-52",
		"BANAL-20-103",
		"RaTG13",
		/*
			"recCA",
			"ChimericAncestor",
			"BANAL-20-116",
			"BANAL-20-247",
			"Rp22DB167",
			"Ra22QT77",
			"Ra22QT106",
			"Ra22QT137",
			"Ra22QT135",
			"RacCS264",
			"RacCS224",
			"RacCS253",
			"Rp22DB159",
		*/
	}

	g := loadGenomes(fnames)

	if orgMaps {
		showOrgMaps(g)
		return
	}

	nd := findNucDistro(g)
	nd.Show()

	// How many silent muts to apply per genome? If they set 0 that means
	// "auto" so use the same number as there are between that genome and WH1.
	mutsPerGenome := findMutsPerGenome(fnames, nMuts)

	// Construct the trial objects
	spacingTrial := SpacingTrial{
		func(genome *genomes.Genomes, numMuts int, results chan interface{}) {
			SpacingTrials(genome, nd, nTrials/nThreads,
				numMuts, countSites, results)
		}}

	tamperTrial := TamperTrial{
		func(genome *genomes.Genomes, numMuts int, results chan interface{}) {
			TamperTrials(genome, nd,
				nTrials/nThreads, numMuts, nEdits, results)
		}}

	trials := map[string]Trial{
		"spacing": &spacingTrial,
		"tamper":  &tamperTrial,
	}

	trial := trials[trialType]

	fd, err := os.Create(resultsName)
	if err != nil {
		log.Fatal("Can't create results file")
	}
	defer fd.Close()

	resultsWriter := bufio.NewWriter(fd)
	writeParams(resultsWriter, nTrials, nMuts, nEdits)

	trial.WriteHeadings(resultsWriter)
	results := make(chan interface{}, 1000)

	if trialType == "tamper" {
		// Write the reference values into the results file
		for i := 0; i < len(fnames); i++ {
			CountSilentInSitesReference(fnames[i], RE_SITES, results)
		}
	}

	var wg sync.WaitGroup

	// Cut the work up unto nThreads pieces, all writing their results to a
	// single channel. Each thread will do a portion of the tests but for all
	// genomes
	for i := 0; i < nThreads; i++ {
		wg.Add(len(g))

		go func() {
			for j := 0; j < len(g); j++ {
				trial.Run(g[j], mutsPerGenome[j], results)
				wg.Done()
			}
		}()
	}

	// Keep reading out of the results channel and writing to the results file
	// until everyone has finished (we will write to stop once wg has
	// completed)
	stop := make(chan bool)
	go func(stop chan bool) {
	loop:
		for {
			select {
			case r := <-results:
				trialResult := r.(TrialResult)
				trialResult.Write(resultsWriter)
			case <-stop:
				break loop
			}
		}
		resultsWriter.Flush()
		fmt.Printf("Wrote %s\n", resultsName)
	}(stop)

	wg.Wait()
	stop <- true
}
