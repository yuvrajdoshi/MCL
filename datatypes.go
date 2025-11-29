package main

type MatrixData [][]float64

type Matrix struct {
	Data    MatrixData
	GeneIDs []string
}

type Tree []*Node

type Node struct {
	Label          string
	Child1, Child2 *Node
	Age            float64

	// only for dendrogram plotting
	X, Y int
}

type DTNode struct {
	left, right, parent *DTNode
	rev                 bool
	id                  int
	height              float64
	pathMin             float64
}

type Edge struct {
	U, V   int
	Weight float64
}

type Graph struct {
	Nodes int
	Edges []Edge
}

type LouvainResult map[int][]int

type MCLResult map[int][]int
