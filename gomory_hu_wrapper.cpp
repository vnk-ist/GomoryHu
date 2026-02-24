#include <stdio.h>
#include <stdlib.h>
#include <iostream>
#include <vector>
#include <algorithm>
#include "gomory_hu.h"

int maxflow_total_num;
double maxflow_time;
double maxflow_total_node_num;
double maxflow_total_edge_num;

double GH_total_node_num;
double GH_total_edge_num;


////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////////////////////


GomoryHu::GomoryHu(int node_num, int edge_num_max)
	: nonterminals(NULL)
{
	input = new TmpGraph<GH_REAL>(node_num, edge_num_max);
}

GomoryHu::GomoryHu(TmpGraph<GH_REAL>* _input) 
	: input(_input),
	  parents(NULL),
	  costs(NULL),
	  nonterminals(NULL)
{
}

GomoryHu::~GomoryHu()
{
	if (input) delete input;
	if (parents) delete [] parents;
	if (costs) delete [] costs;
	if (nonterminals) delete [] nonterminals;
}

void GomoryHu::SetNonterminal(int i)
{
	if (!nonterminals)
	{
		nonterminals = new int[input->n];
		memset(nonterminals, 0, input->n*sizeof(int));
	}
	nonterminals[i] = 1;
}

void GomoryHu::ComputePostorder(int* postorder)
{
	int i;
	int* child = new int[2*node_num];
	int* sibling = child + node_num;

	for (i=0; i<node_num; i++) child[i] = -1;
	int root = -1;
	for (i=0; i<node_num; i++)
	{
		int p = parents[i];
		if (p >= 0)
		{
			sibling[i] = child[p];
			child[p] = i;
		}
		else root = i;
	}

	i = root;
	int k = 0;
	while ( 1 )
	{
		if (child[i] >= 0)
		{
			i = child[i];
			continue;
		}
		while ( 1 )
		{
			postorder[k ++] = i;
			if (sibling[i] >= 0) break;
			i = parents[i];
			if (i == root) { postorder[k] = i; break; }
		}
		if (i == root) break;
		i = sibling[i];
	}

	delete [] child;
}

int ComputeTreeDiameter(int n, int* parents, int* postorder)
{
	int k, i;
	int* D = new int[2*n];
	int* E = D + n;
	memset(D, 0, n*sizeof(int));

	int D_max = 0;
	E[postorder[n-1]] = 0;
	for (k=n-2; k>=0; k--)
	{
		i = postorder[k];
		E[i] = 1 + E[parents[i]];
	}
	for (k=0; k<n-1; k++)
	{
		i = postorder[k];
		if (D_max < D[i] + E[i]) D_max = D[i] + E[i];
		int p = parents[i];
		int Dp = D[i] + 1;
		if (D_max < D[p] + Dp) D_max = D[p] + Dp;
		if (D[p] < Dp) D[p] = Dp;
	}
	delete [] D;
	return D_max;
}


void GomoryHu::Solve()
{
	int i, n = node_num = input->n, m = input->m;

	parents = new int[n];
	costs = new GH_REAL[n];

	maxflow_total_num = 0;
	maxflow_time = maxflow_total_node_num = maxflow_total_edge_num = 0;
	GH_total_node_num = GH_total_edge_num = 0;
	double T_start = get_time();

	if (options.method == Options::METHOD_OC)
	{
		SolveOC(parents, costs);
	}
	else
	{
		SolveGH(parents, costs);
	}
	double T = get_time();

	if (options.verbose >= 1)
	{
		GH_REAL cut_min = 0, cut_max = 0;
		double cut_sum = 0;
		int checksum = 0;
		bool flag = false;
		for (i=0; i<n; i++)
		{
			if (parents[i] < 0) continue;
			if (!flag) { cut_min = cut_max = costs[i]; flag = true; }
			else
			{
				if (cut_min > costs[i]) cut_min = costs[i];
				if (cut_max < costs[i]) cut_max = costs[i];
			}
			cut_sum += costs[i];
			checksum = ((int)(checksum + costs[i])) % 1234;
		}
		if (options.method == Options::METHOD_OC) std::cout << "OC ALGORITHM. ";
		else                                      std::cout << "GH ALGORITHM. ";
		std::cout << "Graph size: (n,m) = (" << n << "," << m << "), ";
		int* postorder = new int[n];
		ComputePostorder(postorder);
		std::cout << "tree diameter: " << ComputeTreeDiameter(n, parents, postorder) << "\n";
		delete [] postorder;
		std::cout << "cut values: (min,max,average)=(" << cut_min << "," << cut_max << "," << cut_sum/(n-1) << "), checksum=" << checksum << "\n";
		std::cout << maxflow_total_num << " maxflows, total graph size = (n*" << ((double)maxflow_total_node_num) / n << ", m*"
			<< ((double)maxflow_total_edge_num) / m << ")\n";
		if (options.method == Options::METHOD_OC)
		{
			std::cout << "total GH graph size = (n*" << ((double)GH_total_node_num) / n << ", m*"
				<< ((double)GH_total_edge_num) / m << ")\n";
		}
		std::cout << "maxflow time: " << maxflow_time << " secs\n";
		std::cout << "total   time: " << T - T_start << " secs\n";
	}
}

