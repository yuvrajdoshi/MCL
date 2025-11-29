package main

import (
	"fmt"
	// "log"
	// "os"
)

const beta = 6.0

func main() {
	//fmt.Println("Running R script to process raw counts")
	//ImportCountData()

	inputFile := "OsmoticStressAllTimepointsTPM.csv"

	fmt.Printf("Loading %s into memory for initiation...\n", inputFile)
	tpmMatrix := ReadCountData(inputFile)

	fmt.Println("Starting correlation.....")
	correlation := PearsonMatrix(tpmMatrix.Data)

	fmt.Println("Creating a TOM matrix.....")
	TOM := TOMatrix(beta, correlation)
	/*
			outputMatrix := "TOM_Output.csv"
			fmt.Printf("Saving TOM matrix to %s.....\n", outputMatrix)

			err := SaveMatrix(outputMatrix, TOM, tpmMatrix.GeneIDs)
			if err != nil {
				log.Fatalf("Failed to save the file: %v", err)
			}
			fmt.Printf("Correlation Matrix File Created.")

			fmt.Println("Calculating Distance Matrix...")
			distMatrix := CreateDistanceMatrix(TOM)

			outputMatrix1 := "Distance_Output.csv"
			fmt.Printf("Saving distance matrix to %s.....\n", outputMatrix1)
			err2 := SaveMatrix(outputMatrix1, distMatrix, tpmMatrix.GeneIDs)
			if err2 != nil {
				log.Fatalf("Failed to save the file: %v", err2)
			}
			fmt.Printf("Distance Matrix File Created.")


			fmt.Println("Parsing data from distance matrix output file...")
			distMatrixObject := Matrix{
				Data:    ParseDistances("Distance_Output.csv"),
				GeneIDs: ParseGeneIDs("Distance_Output.csv"),
			}
			fmt.Println("Data parsed! Clustering genes...")

			completeLinkageOutput := CompleteLinkage(distMatrixObject)
			fmt.Println("Complete Linkage clustering done!")
			//wardsLinkageOutput := WardsLinkage(distMatrixObject)

			fmt.Println("Drawing dendrograms...")

			// Layout settings (tweak to taste)
			radius := 20
			spacingX := 120
			levelHeight := 120
			margin := 50
			numNodes := len(completeLinkageOutput)

			// Generate
			svg := renderSVG(completeLinkageOutput[numNodes-1], radius, spacingX, levelHeight, margin)

			// Write file
			f, err := os.Create("tree.svg")
			if err != nil {
				log.Fatal(err)
			}
			defer f.Close()

			_, _ = f.WriteString(svg)
			log.Println("Wrote tree.svg")



			fmt.Println("Parsing data from TOM matrix output file...")
		    tomData := ParseDistances("TOM_Output.csv")
		    geneIDs := ParseGeneIDs("TOM_Output.csv")

		    mat := Matrix{
		        Data:    tomData,
		        GeneIDs: geneIDs,
		    }
		    fmt.Println("TOM matrix loaded.")

			k := 27
		    fmt.Printf("Building KNN graph with k=%d...\n", k)
		    g := BuildKNNGraph(mat, k)
		    fmt.Println("Graph built.")

		    fmt.Println("Running Louvain community detection...")
		    modules := Louvain(g)
		    fmt.Println("Louvain clustering complete.")
	*/

	fmt.Println("Applying Hard Threshold to TOM...")
	FilterTOM(TOM, 0.001)
	fmt.Println("Running MCL....")
	ranMCL := MCL(TOM, 4.0, 0.000, 50)

	fmt.Println("Extracting Modules....")
	modules := GetClusters(ranMCL)

	PrintModules(modules, tpmMatrix.GeneIDs)
}
