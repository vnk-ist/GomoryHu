#ifndef __IBFS_OPTIONS_H__
#define __IBFS_OPTIONS_H__

#include <stdio.h>
#include <stdlib.h>

struct IBFSOptions
{
	IBFSOptions() : 
		segm(2), augment_strategy(0), three_pass_threshold(2), reset_trees_freq(2.0),
		never_reuse(0), alternate_trees(0), Lmax(0), check_optimality(0), verbose(1)  {}
	void Print()
	{
		printf("segm=%d, augment_strategy=%d, three_pass_threshold=%d\n", segm, augment_strategy, three_pass_threshold);
	}

	int segm;
	// 0: make the SOURCE segment maximal (if there are multiple solutions)
	// 1: make the SINK segment maximal
	// 2: no preference.
	// With option 0 (resp. 1) the algorithm will terminate when the SINK (resp. the SOURCE)
	// search trees cannot grow anymore. With option 2, it terminates when either of the trees cannot grow.

	int augment_strategy; // 0,1,2.
	                      // option 0 means pushing the bottleneck capacity of each augmenting path, as in the paper "Maximum flows by incremental breadth-first search".
	                      // options 1,2 try to push more flow (creating excesses / deficits on the way), as in the paper "Faster and more dynamic maximum flow by incremental breadth-first search"
	int three_pass_threshold;
	double reset_trees_freq;

	int never_reuse; // never reuse search trees, always start from scratch
	int alternate_trees;
	int Lmax; // stop after reaching distance Lmax from a terminal (for debugging)
	int check_optimality; // after running maxflow, check for augmenting paths from s to t (for debugging)
	int verbose;
};
	



#endif
