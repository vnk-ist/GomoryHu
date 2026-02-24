#ifndef __GOMORY_HU__
#define __GOMORY_HU__

#include <iostream>
#include "timer.h"
#include "IBFS/ibfs_options.h"
#include "IBFS/tmp_graph.h"

typedef int GH_REAL; // should match tcaptype / captype / flowtype in IBFS/ibfs.h

class GomoryHu
{
public:
	GomoryHu(int node_num, int edge_num_max);
	GomoryHu(TmpGraph<GH_REAL>* input); // alternative method to specify graph. Note: input should have been created with 'new', the code will call 'delete input'.
	~GomoryHu();
	void AddEdge(int i, int j, GH_REAL w) { input->AddEdge(i, j, w); }
	
	struct Options // OC algorithm
	{
		Options() : method(METHOD_OC), gh_st_select(2), verbose(1) { maxflow_options.verbose = 0; }

		IBFSOptions maxflow_options;

		typedef enum
		{
			METHOD_OC,
			METHOD_GH
		} Method;
		Method method;

		// Selecting a terminal in the GH method. 
		// Suppose e.g. that s was NOT contracted and t was contracted.
		// Then new t is chosen as follows.
		int gh_st_select; // 0 : selected t as the heaviest node (i.e. node with the highest weighted degree)
		                  // Otherwise: explore neighbors of old t layer-by-layer. Stop when found a layer with eligible node.
		                  // 1 : in this layer, pick heaviest node.
		                  // 2 : in this layer, pick node that is (approximately) closest to s. If there are ties, use weighted degree.

		int verbose;
	} options;

	void Solve();

	// if we are only interested in minimum s-t cuts for nodes s,t \in U \subset V
	// then one may call SetNonterminal(i) before Solve() for nodes i \in V-U (to speed up computations).
	// Currently, implemented only for METHOD_OC.
	void SetNonterminal(int i);

	// after Solve() the tree can be retrieved via the following tree functions
	int GetRoot() { return root; }
	int GetParent(int i) { return parents[i]; } // if i is the root then returns -1, otherwise returns node_id in [0, node_num-1]
	GH_REAL GetCost(int i) { return costs[i]; } // returns the cost of edge (i, parent(i))

	// postorder must be an array of size 'node_num'. Sets it to the postorder of the GH tree
	// (with postorder[node_num-1] == root)
	void ComputePostorder(int* postorder);

private:
	int node_num;
	TmpGraph<GH_REAL>* input;
	int* nonterminals;
	int* parents;
	int root;
	GH_REAL* costs;

	void SolveOC(int* parents, GH_REAL* cut_costs);
	void SolveGH(int* parents, GH_REAL* cut_costs);
};







////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////






#endif
