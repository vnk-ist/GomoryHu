#define _CRT_SECURE_NO_WARNINGS


#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "block.h"
#include "timer.h"
#include "ibfs.h"














////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////




struct IBFSOptions options;





TmpGraph<int>* CreateGridGraph(int X, int Y, int& s, int &t, bool grid8 = false)
{
	int n = X*Y, m = 4*n;
	TmpGraph<int>* g = new TmpGraph<int>(n+2, m+n);
	s = n; t = n+1;

	Graph h(n, m);
	h.options = options;

	int x, y, e;
	for (x=0; x<X; x++)
	for (y=0; y<Y; y++)
	{
		int i = x + y*X, j;
		for (e=0; e<((grid8) ? 4 : 2); e++)
		{
			if      (e==0) { if (x == X-1) break; j = i + 1; }
			else if (e==1) { if (y == Y-1) break; j = i + X; }
			else if (e==2) { if (x == X-1 || y == Y-1) break;  j = i + X + 1; }
			else if (e==3) { if (x == 0   || y == Y-1) break; j = i + X - 1; }
			int w = rand() % 10;
			g->AddEdge(i, j, w);
		}
	}
	int i, N = rand() % (n+1);
	for (i=0; i<N; i++)
	{
		int w = rand()%21-10;
		if (w > 0) g->AddEdge(s, i, w);
		if (w < 0) g->AddEdge(i, t, -w);
	}
	return g;
}


int Run(TmpGraph<int>* g, int s, int t)
{
	int n = g->n, m = g->m;

	Graph h(n, m);
	h.options = options;

	int i, e;

	int* excesses = new int[n];
	for (i=0; i<n; i++) excesses[i] = 0;

	for (e=0; e<m; e++)
	{
		int i = g->edges[2*e], j = g->edges[2*e+1];
		int w = g->weights[e];
		if ((i==j) || (i==t) || (j==s) || (i==s && j==t)) continue;
		if (i == s)
		{
			excesses[j] += w;
		}
		else if (j == t)
		{
			excesses[i] -= w;
		}
		else
		{
			h.add_edge(i, j, w, 0);
		}
	}

	for (i=0; i<n; i++)
	{
		if (excesses[i] > 0)      h.add_tweights(i, excesses[i], 0);
		else if (excesses[i] < 0) h.add_tweights(i, 0, -excesses[i]);
	}

	int flow;
	double T_start = get_time();
	flow = h.maxflow();
	printf("flow=%d\n", (int) flow);
	printf("time=%f secs\n", get_time() - T_start);

	delete [] excesses;

	return flow;
}



void RunDynamic(TmpGraph<int>* g, int s, int t)
{
	int n = g->n, m = g->m;

	Graph h(n, m);
	h.options = options;

	int i, e;

	int* excesses = new int[n];
	for (i = 0; i < n; i++) excesses[i] = 0;

	for (e = 0; e < m; e++)
	{
		int i = g->edges[2 * e], j = g->edges[2 * e + 1];
		int w = g->weights[e];
		if ((i == j) || (i == t) || (j == s) || (i == s && j == t)) continue;
		if (i == s)
		{
			excesses[j] += w;
		}
		else if (j == t)
		{
			excesses[i] -= w;
		}
		else
		{
			h.add_edge(i, j, w, 0);
		}
	}

	for (i = 0; i < n; i++)
	{
		if (excesses[i] > 0)      h.add_tweights(i, excesses[i], 0);
		else if (excesses[i] < 0) h.add_tweights(i, 0, -excesses[i]);
	}

	int flow;
	double T_start = get_time();
	flow = h.maxflow();
	printf("flow=%d\n", (int)flow);
	printf("time=%f secs\n", get_time() - T_start);

	int iter;
	
	for (iter = 0; iter < 0*n; iter++)
	{
		i = rand() % n;
		h.add_tweights(i, rand()%10, rand() % 10);
		h.mark_node(i);
		h.maxflow();
	}
	

	for (iter = 0; iter < 5; iter++)
	{
		e = rand() % m;
		int i = g->edges[2 * e], j = g->edges[2 * e + 1];
		if (i == s || i == t || j == s || j == t || i == j) continue;
		Graph::arc_id a = h.locate_arc(i, j);
		int w = h.get_rcap(i, a) + h.get_rev_rcap(i, a);
		int w_new = rand() % 10;
		//h.update_edge(i, a, w_new - w, 0);
		if (rand() % 2) h.update_edge(i, a, w_new - w, 0);
		else            h.update_edge(i, a, 0, w_new - w);
		g->weights[e] = w_new;
		h.mark_node(i);
		h.mark_node(j);
		flow = h.maxflow();
	}

	//assert(flow == Run(g, s, t));

	delete[] excesses;
}











int main()
{
	int seed;
	int s, t;

	options.check_optimality = 1;
		
	for (seed=1334; ; seed++)
	{
		srand(seed);
		printf("seed=%d\n", seed);

		TmpGraph<int>* g = CreateGridGraph(5, 5, s, t);
		RunDynamic(g, s, t);
		delete g;
	}
	return 0;
}







