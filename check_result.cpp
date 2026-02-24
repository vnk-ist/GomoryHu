#define _CRT_SECURE_NO_WARNINGS

#define TMP_GRAPH_IO

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <vector>
#include <algorithm>
#include "gomory_hu.h"

#define IBFS_NAMESPACE CHECK_RESULT
#include "IBFS/ibfs.cpp"

using namespace CHECK_RESULT;


int ComputeCut(TmpGraph<int>* input, int s, int t)
{
	int i, e, n = input->n;

	Graph g(n, input->m);
	g.options.verbose = 0;

	int* W = new int[n];
	memset(W, 0, n*sizeof(int));
	for (e=0; e<input->m; e++)
	{
		int i = input->edges[2*e], j = input->edges[2*e+1], w = input->weights[e];
		g.add_edge(i, j, w, w);
		W[i] += w;
		W[j] += w;
	}
	int W_max = 0;
	for (i=0; i<n; i++) { if (W_max < W[i]) W_max = W[i]; }
	W_max += 1;
	delete [] W;

	g.add_tweights(s, W_max, 0);
	g.add_tweights(t, 0, W_max);
	g.maxflow();

	int cost = 0;
	for (e=0; e<input->m; e++)
	{
		if (g.what_segment(input->edges[2*e]) != g.what_segment(input->edges[2*e+1])) cost += input->weights[e];
	}
	return cost;
}








void CheckResult(TmpGraph<int>* g, GomoryHu* gh, int cut_number_max)
{
	double T = get_time();
	int s, n = g->n;
	int cut_number = 0;
	if (cut_number_max <= 0) cut_number_max = n-1;
	printf("checking cut values for %d edges... ", cut_number_max); fflush(stdout);
	for (s=0; s<n; s++)
	{
		int t = gh->GetParent(s);
		if (t < 0) continue;

		double t0 = get_time();
		int cost0 = ComputeCut(g, s, t);
		if (cost0 != gh->GetCost(s))
		{
			std::cout << "(s,t)=(" << s << "," << t << "): true cost=" << cost0 << " cost in GH tree=" << gh->GetCost(s) << "\n";
			std::cout << "ERROR\n"; exit(1);
		}
		if (++ cut_number >= cut_number_max) break;
	}
	T = get_time() - T;
	printf("correct (%.6f seconds)\n", T);
}







