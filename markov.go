package main

import (
	"math"

	"gonum.org/v1/gonum/mat"
)

func MCL(matrix MatrixData, inflation, prune float64, iterations int) MatrixData {
	m := CopyMatrix(matrix)
	NormalizeMatrix(m)

	for i := 0; i < iterations; i++ {
		m = MultiplyMatrix(m) //optimised multiplication function
		InflateMatrix(m, inflation)
		NormalizeMatrix(m)
		PruneMatrix(m, prune)
	}

	return m
}

func GetClusters(m MatrixData) MCLResult {
	clusters := make(MCLResult)

	for j := 0; j < len(m); j++ {
		maxVal := 0.0
		att := -1
		for i := 0; i < len(m); i++ {
			if m[i][j] > maxVal {
				maxVal = m[i][j]
				att = i
			}
		}
		if att != -1 {
			clusters[att] = append(clusters[att], j)
		}
	}
	return clusters
}

func InflateMatrix(m MatrixData, pwr float64) {
	for i := 0; i < len(m); i++ {
		for j := 0; j < len(m[i]); j++ {
			if m[i][j] > 0 {
				m[i][j] = math.Pow(m[i][j], pwr)
			}
		}
	}
}

func NormalizeMatrix(m MatrixData) {
	n := len(m)
	for j := 0; j < n; j++ {
		sum := 0.0
		for i := 0; i < n; i++ {
			sum += m[i][j]
		}
		if sum > 0 {
			for i := 0; i < n; i++ {
				m[i][j] /= sum
			}
		}
	}
}

func PruneMatrix(m MatrixData, threshold float64) {
	for i := 0; i < len(m); i++ {
		for j := 0; j < len(m[i]); j++ {
			if m[i][j] < threshold {
				m[i][j] = 0
			}
		}
	}
}

func CopyMatrix(m MatrixData) MatrixData {
	copiedM := make(MatrixData, len(m))
	for i := range m {
		copiedM[i] = make([]float64, len(m[i]))
		copy(copiedM[i], m[i])
	}
	return copiedM
}

func MultiplyMatrix(m MatrixData) MatrixData {
	n := len(m)

	matrixFlat := make([]float64, n*n)
	index := 0
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			matrixFlat[index] = m[i][j]
			index++
		}
	}
	denseMatrix := mat.NewDense(n, n, matrixFlat)

	var product mat.Dense
	product.Mul(denseMatrix, denseMatrix)

	result := make(MatrixData, n)
	for i := 0; i < n; i++ {
		row := product.RawRowView(i)
		result[i] = make([]float64, n)
		copy(result[i], row)
	}
	return result
}
