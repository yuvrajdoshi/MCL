package main

import (
	"bufio"
	"encoding/csv"
	"fmt"
	"io"
	"log"
	"os"
	"strconv"
	"strings"

	rclient "github.com/senseyeio/roger"
)

// ImportCountData runs the CoExpressionPreprocessing R script and save the output csv files locally
func ImportCountData() {
	// Connect to Rserve
	client, err := rclient.NewRClient("127.0.0.1", 6311)
	if err != nil {
		log.Fatalf("Failed to connect to Rserve: %v", err)
	}

	// Create R session
	session, err := client.GetSession()
	if err != nil {
		log.Fatalf("Failed to create R session: %v", err)
	}
	defer session.Close()

	// Get project working directory
	wd, err := os.Getwd()
	if err != nil {
		log.Fatalf("Failed to get working directory: %v", err)
	}

	// Assign working directory to R as variable project_wd
	err = session.Assign("project_wd", wd)
	if err != nil {
		log.Fatalf("Failed to assign project_wd to R: %v", err)
	}

	// THIS STILL DOES NOT WORK :(
	// Read the R script from file
	scriptPath := "CoExpressionPreprocessing.R"

	scriptContent, err := os.ReadFile(scriptPath)
	if err != nil {
		log.Fatalf("Failed to read R script: %v", err)
	}

	// Execute the R script
	cmd := fmt.Sprintf(`eval(parse(text=%q))`, string(scriptContent))

	_, err = session.Eval(cmd)
	if err != nil {
		log.Fatalf("Failed to run R script: %v", err)
	}

	fmt.Println("R script executed successfully!")
}

// ReadCountData takes an individual fileName output by ImportCountData and returns a Matrix object with the TPM values as .data and the rownames as .geneID
func ReadCountData(fileName string) Matrix {
	// Open the CSV file
	file, err := os.Open(fileName)
	if err != nil {
		log.Fatalf("Failed to open file: %v", err)
	}
	defer file.Close()

	reader := csv.NewReader(file)
	records, err := reader.ReadAll()
	if err != nil {
		log.Fatalf("Failed to read CSV: %v", err)
	}

	if len(records) < 2 {
		log.Fatalf("CSV must have at least one header row and one data row")
	}

	// Extract row names and TPM values
	var TPMdata Matrix
	geneIDs := make([]string, 0, len(records)-1)
	data := make([][]float64, 0, len(records)-1)

	// Iterate over rows (skip header)
	for _, row := range records[1:] {
		geneIDs = append(geneIDs, row[0]) // first column is gene name

		// Convert remaining columns to int
		counts := make([]float64, len(row)-1)
		for i, val := range row[1:] {
			num, err := strconv.ParseFloat(val, 64)
			if err != nil {
				log.Fatalf("Invalid number in CSV: %v", err)
			}
			counts[i] = num
		}
		data = append(data, counts)
	}

	TPMdata.Data = data
	TPMdata.GeneIDs = geneIDs

	return TPMdata
}

// SaveMatrix writes a 2D float matrix to a CSV file with Row/Col headers
func SaveMatrix(filename string, data MatrixData, names []string) error {
	file, err := os.Create(filename)
	if err != nil {
		return err
	}
	defer file.Close()

	writer := csv.NewWriter(file)
	defer writer.Flush()

	header := append([]string{""}, names...)
	if err := writer.Write(header); err != nil {
		return err
	}
	for i, row := range data {
		csvRow := make([]string, 0, len(row)+1)
		csvRow = append(csvRow, names[i])

		for _, val := range row {
			csvRow = append(csvRow, fmt.Sprintf("%g", val))
		}

		if err := writer.Write(csvRow); err != nil {
			return err
		}
	}

	return nil
}

// ParseDistances takes in a distance matrix csv and collects the values in a MatrixData object
func ParseDistances(filename string) MatrixData {
	var data MatrixData

	f, err := os.Open(filename)
	if err != nil {
		panic(err)
	}
	defer f.Close()

	reader := bufio.NewReader(f)

	// Skip the first line (just geneIDs)
	_, err2 := reader.ReadString('\n')
	if err2 != nil && err2 != io.EOF {
		panic(err2)
	}

	for {
		line, err := reader.ReadString('\n')
		if len(line) > 0 {
			parts := strings.Split(line, ",")
			row := make([]float64, len(parts)-1)

			// skip the first element of each row (gene ids)
			for i := 1; i < len(parts)-1; i++ {
				v, err := strconv.ParseFloat(strings.TrimSpace(parts[i]), 64)
				if err != nil {
					panic(err)
				}
				row[i] = v
			}

			data = append(data, row)
		}
		if err == io.EOF {
			break
		}
		if err != nil {
			panic(err)
		}
	}

	return data
}

// ParseGeneIDs takes in a distance matrix csv and collects the gene ids into a slice of strings
func ParseGeneIDs(filename string) []string {
	f, err := os.Open(filename)
	if err != nil {
		panic(err)
	}
	defer f.Close()

	reader := bufio.NewReader(f)
	line, err2 := reader.ReadString('\n')
	if err2 != nil && err2 != io.EOF {
		panic(err2)
	}
	geneIDs := strings.Split(line, ",")

	// first is blank
	return geneIDs[1:]
}

func PrintModules(modules MCLResult, geneIDs []string) {
    fmt.Println("\n MCL Summary")

    totalGenes := 0
    for _, genes := range modules {
        totalGenes += len(genes)
    }

    fmt.Printf("Total modules: %d\n", len(modules))
    fmt.Printf("Total genes:   %d\n\n", totalGenes)

    fmt.Println("Module | Size")
    fmt.Println("-----------------")

    for id, genes := range modules {
        fmt.Printf("%6d | %4d genes\n", id, len(genes))
    }

    // Output folder
    // The underscore _ ignores the error if the folder already exists
    _ = os.Mkdir("outputMCL", 0755)

    for id, genes := range modules {
        filename := fmt.Sprintf("outputMCL/module_%d.txt", id)
        
        // 1. Create the file
        f, err := os.Create(filename)
        if err != nil {
            fmt.Printf("Error creating file %s: %v\n", filename, err)
            continue
        }

        // ⚠️ CRITICAL CHANGE: 
        // Do NOT put 'defer f.Close()' here. It will crash your computer if you have many modules.

        // 2. Write to the file
        fmt.Fprintf(f, "Module %d (%d genes)\n", id, len(genes))
        fmt.Fprintln(f, "Genes:")

        for _, idx := range genes {
            if idx < len(geneIDs) {
                fmt.Fprintln(f, geneIDs[idx])
            }
        }

        // 3. Print Top 10 genes to terminal
        fmt.Printf("\nModule %d (%d genes)\n", id, len(genes))
        fmt.Println("Top 10 genes:")
        for i := 0; i < 10 && i < len(genes); i++ {
            fmt.Println(" ", geneIDs[genes[i]])
        }
        fmt.Printf("Full list saved to: %s\n", filename)

        // 4. CLOSE THE FILE MANUALLY HERE
        f.Close()
    }
}

func FilterTOM(tom MatrixData, threshold float64) {
    cutoff := 0
    totalEdges := len(tom) * len(tom)
    
    for i := 0; i < len(tom); i++ {
        for j := 0; j < len(tom[i]); j++ {
            // Keep self-loops (i==j), but cut weak off-diagonal links
            if i != j && tom[i][j] < threshold {
                tom[i][j] = 0.0
                cutoff++
            }
        }
    }
    fmt.Printf("Filter Report: Removed %d weak edges (%.2f%% of graph).\n", 
        cutoff, float64(cutoff)/float64(totalEdges)*100)
}