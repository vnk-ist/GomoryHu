#define _CRT_SECURE_NO_WARNINGS

#define TMP_GRAPH_IO

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "gomory_hu.h"
#include "IBFS/tmp_graph.h"


void CheckResult(TmpGraph<int>* g, GomoryHu* gh, int cut_number);




void Usage(const char* s)
{
	printf("Usage: %s [options] <filename>\n", s);
	printf("options:\n");
	printf(" -oc            use ordered cuts (default)\n");
	printf(" -gh<d>         use Gomory-Hu algorithm (optionally, with parameter gh_st_select=<d>; default is 2)\n");
	printf(" maxflow IBFS options (see ibfs_options.h):\n");
	printf(" -ms<d>         use segm=<d>  (<d>=0,1,2; default is 2)\n");
	printf(" -ma<d>         use augment_strategy=<d>  (<d>=0,1,2; default is 1)\n");
	printf("\n");
	printf(" -v<verbose>    verbose is non-negative integer\n");
	printf(" -c<d>          check the value of the cut for <d> edges of the GH tree (slow, for debugging)\n");
	printf(" -o             save result to <filename>.tree in DIMACS format\n");
	printf(" -O             save result to <filename>.tree in plain format\n");

	exit(1);
}



int main(int argc, char* argv[])
{
	int i;
	TmpGraph<GH_REAL>* g = NULL;

	GomoryHu::Options options;

	const char* filename = NULL;
	int saveresult = 0;
	int check = -1;

	for (i=1; i<argc; i++)
	{
		const char* s = argv[i];
		if (s[0] == '-')
		{
			if (s[1] == 'o' && s[2] == 'c')
			{
				options.method = GomoryHu::Options::METHOD_OC;
			}
			else if (s[1] == 'g' && s[2] == 'h')
			{
				options.method = GomoryHu::Options::METHOD_GH;
				if (s[3] >= '0' && s[3] <= '2') options.gh_st_select = atoi(s+3);
			}
			else if (s[1] == 'm' && s[2] == 's') options.maxflow_options.segm = atoi(s+3);
			else if (s[1] == 'm' && s[2] == 'a') options.maxflow_options.augment_strategy = atoi(s+3);
			else if (s[1] == 'm' && s[2] == 'n') options.maxflow_options.never_reuse = 1;
			else if (s[1] == 'v') options.verbose = options.verbose = atoi(s+2);
			else if (s[1] == 'c') check = atoi(s+2);
			else if (s[1] == 'o') saveresult = 1;
			else if (s[1] == 'O') saveresult = 2;
			else Usage(argv[0]);
		}
		else
		{
			if (filename) Usage(argv[0]);
			filename = s;
		}
	}

	if (!filename) Usage(argv[0]);

	g = ReadDIMACS(filename);

	GomoryHu gh(g);
	
	gh.options = options;
	if (check >= 0)
	{
		TmpGraph<GH_REAL>* g_copy = new TmpGraph<GH_REAL>(g);
		gh.Solve();
		CheckResult(g_copy, &gh, check);
	}
	else
	{
		gh.Solve();
	}

	if (saveresult)
	{
		char SAVEFILE[100];
		snprintf(SAVEFILE, sizeof(SAVEFILE), "%s.tree", filename);
		TmpGraph<int> solution(g->n, g->n-1);
		for (i=0; i<g->n; i++)
		{
			if (gh.GetParent(i) >= 0) solution.AddEdge(i, gh.GetParent(i), gh.GetCost(i));
		}	
		if (saveresult == 1) SaveDIMACS(&solution, SAVEFILE);
		else                 SavePlain(&solution, SAVEFILE);
	}

	return 0;
}












TmpGraph<GH_REAL>* GenerateCycle(int n)
{
	TmpGraph<GH_REAL>* g = new TmpGraph<GH_REAL>(n, n);
	int i;
	for (i=0; i<n; i++)
	{
		int w = rand()%n;
		g->AddEdge(i, (i+1)%n, w);
	}
	return g;
}


TmpGraph<GH_REAL>* GenerateGrid(int X, int Y)
{
	TmpGraph<GH_REAL>* g = new TmpGraph<GH_REAL>(X*Y, 2*X*Y);
	int e, i, j, x, y;
	for (y=i=0; y<Y; y++)
	for (x=0; x<X; x++, i++)
	{
		for (e=0; e<2; e++)
		{
			if (e == 0) { if (x == X-1) continue; j = i + 1; }
			if (e == 1) { if (y == Y-1) continue; j = i + X; }
			int w = rand()%(X*Y);
			g->AddEdge(i, j, w);
		}
	}
	return g;
}


TmpGraph<GH_REAL>* Generate(int n, int m)
{
	TmpGraph<GH_REAL>* g = new TmpGraph<GH_REAL>(n, m);
	int e, i, j;
	for (e=0; e<m; e++)
	{
		i = rand() % n;
		j = rand () % (n-1); if (j >= i) j ++;
		int w = rand()%5;
		g->AddEdge(i, j, w);
	}
	return g;
}


int _main()
{
	int seed;
	const int X = 20, Y = 20;
	const int n = X*Y, m = 60;
	for (seed=86; ; seed++)
	{
		srand(seed);
		printf("seed=%d\n", seed);
		//TmpGraph<GH_REAL>* g = GenerateCycle(n);
		TmpGraph<GH_REAL>* g = GenerateGrid(X, Y);
		//TmpGraph<GH_REAL>* g = Generate(n, m);

		TmpGraph<GH_REAL>* g_copy = new TmpGraph<GH_REAL>(g);
		//g->Print();

		GomoryHu gh(g);
		gh.options.method = (rand() % 2) ? GomoryHu::Options::METHOD_OC : GomoryHu::Options::METHOD_GH;
		//gh.options.maxflow_options.segm = 0;
		gh.options.maxflow_options.check_optimality = 1;
		//gh.options.verbose = 3;
		gh.Solve();

		CheckResult(g_copy, &gh, 0);
		delete g_copy;
		//getchar();
	}
}

