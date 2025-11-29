package main

import (
	"math"

	"gonum.org/v1/gonum/mat"
	"gonum.org/v1/gonum/stat"
)

// This function creates a distance matrix from the correlation matrix from the formula dist = 1 - correlation
func CreateDistanceMatrix(topologicalMatrix MatrixData) MatrixData {
	n := len(topologicalMatrix)

	distanceMatrix := make(MatrixData, n)
	for i := 0; i < len(distanceMatrix); i++ {
		distanceMatrix[i] = make([]float64, n)
	}
	for i := 0; i < len(topologicalMatrix); i++ {
		for j := 0; j < len(topologicalMatrix); j++ {
			distanceMatrix[i][j] = 1 - topologicalMatrix[i][j]
		}
	}
	return distanceMatrix
}

// PearsonMatrix takes in TPMdata.data and returns the pearson correlation values that can be assigned to a new Matrix object in .data (using the same .geneIDs from TPMdata)
func PearsonMatrix(data MatrixData) MatrixData {
	n := len(data)
	corrMatrix := make(MatrixData, n)

	for i := 0; i < n; i++ {
		corrMatrix[i] = make([]float64, n)
		corrMatrix[i][i] = 1
	}
	for i := 0; i < n; i++ {
		for j := i + 1; j < n; j++ {
			pearson := ComputePearsonValue(data[i], data[j])
			corrMatrix[i][j] = pearson
			corrMatrix[j][i] = pearson
		}
	}
	return corrMatrix
}

func ComputePearsonValue(x, y []float64) float64 {
	xStdDev := stat.StdDev(x, nil)
	yStdDev := stat.StdDev(y, nil)
	if xStdDev == 0 || yStdDev == 0 {
		return 0.0
	}
	pearson := stat.Covariance(x, y, nil) / (xStdDev * yStdDev)
	if math.IsNaN(pearson) {
		return 0.0
	}
	return pearson
}

// Function makes the top level matrix
func TOMatrix(beta float64, correlationMatrix MatrixData) MatrixData {
	n := len(correlationMatrix)
	TOM := make(MatrixData, n)
	for r := range TOM {
		TOM[r] = make([]float64, n)
	}
	AdjacencyMatrix := CreateAdjacencyMatrix(beta, correlationMatrix)
	correlationMatrix = nil
	DegreeVector := ComputeDegrees(AdjacencyMatrix)
	L_matrix := ComputeSharedNeigbour(AdjacencyMatrix)

	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			if i == j {
				TOM[i][j] = 1.0
			} else {
				numerator := L_matrix[i][j] + AdjacencyMatrix[i][j]
				denominator := math.Min(DegreeVector[i], DegreeVector[j]) + 1 - AdjacencyMatrix[i][j]

				if denominator == 0 {
					TOM[i][j] = 0
				} else {
					TOM[i][j] = numerator / denominator
				}
			}
		}
	}
	return TOM
}

// This function takes as input the correlation martix and the beta threshold value and returns the signed adjacency matrix
func CreateAdjacencyMatrix(beta float64, correlationMatrix MatrixData) MatrixData {
	n := len(correlationMatrix)
	adj := make(MatrixData, n)
	for r := range adj {
		adj[r] = make([]float64, n)
	}
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			if i == j {
				adj[i][j] = 1.0
				continue
			}
			val := (1 + correlationMatrix[i][j]) / 2
			adj[i][j] = math.Pow(val, beta)
		}
	}
	return adj
}

// This function takes in the adjacency matrix as input and returns the degree of the gene (connections with the other genes)
func ComputeDegrees(adj MatrixData) []float64 {
	degree := make([]float64, len(adj))
	for r := 0; r < len(adj); r++ {
		sum_row := 0.0
		for c := 0; c < len(adj[r]); c++ {
			if r != c {
				sum_row += adj[r][c]
			}
		}
		degree[r] = sum_row
	}
	return degree
}

//Thsi function uses the mat package from the 
func ComputeSharedNeigbour(adj MatrixData) MatrixData {
	n := len(adj)

	matrixFlat := make([]float64, n*n)
	index := 0
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			matrixFlat[index] = adj[i][j]
			index++
		}
	}
	DenseMatrix := mat.NewDense(n, n, matrixFlat)

	var Product mat.Dense
	Product.Mul(DenseMatrix, DenseMatrix)

	SharedNeighbour := make([][]float64, n)
	for i := 0; i < n; i++ {
		r := Product.RawRowView(i)

		SharedNeighbour[i] = make([]float64, n)
		copy(SharedNeighbour[i], r)
	}
	return SharedNeighbour
}
