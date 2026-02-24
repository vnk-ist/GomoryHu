/*
	Copyright Vladimir Kolmogorov (vnk@ist.ac.at)

	This file is part of GomoryHu.

	GomoryHu is free software: you can redistribute it and/or modify
	it under the terms of the GNU General Public License as published by
	the Free Software Foundation, either version 3 of the License, or
	(at your option) any later version.

	GomoryHu is distributed in the hope that it will be useful,
	but WITHOUT ANY WARRANTY; without even the implied warranty of
	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
	GNU General Public License for more details.

	You should have received a copy of the GNU General Public License
	along with GomoryHu.  If not, see <http://www.gnu.org/licenses/>.
*/

/*
	For description, license, example usage see README.TXT.
*/



#ifndef __IBFS_H__
#define __IBFS_H__


#ifndef IBFS_BASE_H
#define IBFS_BASE_H "BASE/base.h"
#endif


#include <string.h>
#include <iostream>
#include <assert.h>
#include "block.h"
#include "timer.h"
#include "tmp_graph.h"
#include "buckets.h"
#include "ibfs_options.h"


#define IBFS_SPECIAL_ORPHANS_LIST
#define IBFS_QUEUE_FLAG // if defined, then nodes are added to the active queue at most once

#ifdef IBFS_NAMESPACE
namespace IBFS_NAMESPACE {
#endif

	
class Graph
{
public:

#define NODE_ID_BIT_NUM 32	
	typedef uint32_t node_id;
	typedef uint32_t arc_id;

	typedef int tcaptype; // capacities of edges between terminals (sources / sink) and non-terminals
	typedef int captype;  // capacities of edges between non-terminals
	typedef int flowtype; // total value of the flow (can be e.g. double)

	Graph(unsigned int node_num, unsigned int edge_num_max, unsigned int node_num_extra=0);
	Graph(TmpGraph<captype>* g, unsigned int node_num_extra=0);
	~Graph();

	IBFSOptions options;

	///////////////////////////////////////////////////////////////
	//          BASIC FUNCTIONS FOR SIMPLE USAGE                 //
	///////////////////////////////////////////////////////////////

	// Adds a bidirectional edge between 'i' and 'j' with the weights 'cap' and 'rev_cap'.
	// Can be called at most 'edge_num_max' times, and only be called before the first 'maxflow()'
	void add_edge(node_id i, node_id j, captype cap, captype rev_cap);

	// Adds new edges 'SOURCE->i' and 'i->SINK' with corresponding weights.
	// Can be called multiple times for each node. 
	// Weights can be negative.
	// IMPORTANT: if it is called after the first maxflow then mark_node(i) must also be called for this node (at least once).
	void add_tweights(node_id i, tcaptype cap_source, tcaptype cap_sink);

	// Computes the maxflow. Can be called several times.
	flowtype maxflow();

	// After maxflow is computed, this function returns to which
	// segment the node 'i' belongs (0 means SOURCE, 1 means SINK).
	int what_segment(node_id i); 

	// returns the number of nodes with segment s (where s is 0 or 1)
	int get_segment_size(int s);

	///////////////////////////////////////////////////////////////
	//                    ADVANCED USAGE                         //
	///////////////////////////////////////////////////////////////

	// For efficiency, it's better to call this function for pairs (i,j) in the same order that the edges were added to the graph.
	// Can only be called after the first maxflow().
	// Such edge must have been added previously (otherwise the function willl call exit()).
	// Calling this function repeatedly for the same pair (i,j) will return all such arcs in a cyclic order.
	// The returned arc_id can be used for reading residual flow or updating edge capacities.
	arc_id locate_arc(node_id i, node_id j);

	// reading residual graph
	tcaptype get_trcap(node_id i) { return nodes[i].excess; } // = residual capacity of SOURCE->i minus residual capacity of i->SINK
	captype get_rcap(node_id i, arc_id a);     // returns residual capacity of arc i->j
	captype get_rev_rcap(node_id i, arc_id a); // returns residual capacity of arc j->i

	// update weights of edge (i,j) (after the first call to maxflow()).
	// delta_cap and delta_rev_cap can be negative (but their sum plus the original capacities should be non-negative).
	// IMPORTANT: if this function is called then mark_node(i) and mark_node(j) must also be called.
	// *** AT THE MOMENT NOT IMPLEMENTED ***
	void update_edge(node_id i, arc_id a, captype delta_cap, captype delta_rev_cap);

	// must be called if add_tweights() or update_edge() have been called for an incident edge 
	void mark_node(node_id i);




	unsigned int get_node_num() { return node_num; }
	unsigned int get_edge_num() { return edge_num; }




	///////////////////////////////////////////////////////////////
	///////////////////////////////////////////////////////////////
	///////////////////////////////////////////////////////////////
	///////////////////////////////////////////////////////////////
	///////////////////////////////////////////////////////////////
	///////////////////////////////////////////////////////////////
	///////////////////////////////////////////////////////////////

protected:
	void init_graph(TmpGraph<captype>* tmp_graph_undirected=NULL);
	void reset_trees();

	struct arc;
	struct node;

	#define IBFS_BASE_GRAPH_SECTION
	#include IBFS_BASE_H
	#undef IBFS_BASE_GRAPH_SECTION

	struct node
	{
		#define IBFS_BASE_GRAPH_NODE_SECTION
		#include IBFS_BASE_H
		#undef IBFS_BASE_GRAPH_NODE_SECTION

		tcaptype	excess;
		int			label;
		arc_id		parent;
#ifdef IBFS_SPECIAL_ORPHANS_LIST
		node_id		bucket_next;
#endif
#ifdef IBFS_QUEUE_FLAG
		unsigned int	queue_flag : 1;
#endif

		unsigned int	is_marked : 1;
		unsigned int	timestamp : 20;
		unsigned int	parent_flag : 1;
	};

	unsigned int		timestamp : 20;

	node				*nodes;
	arc					*arcs;
	unsigned int		node_num, node_num_max, edge_num;

	Buffer				buf;

	flowtype flow;

	node_id			locate_arc_i;
	arc_id				locate_arc_a;

	void PrintGraph();
	void PrintLabels(); // for debugging

	class OrphanNodeList
	{
	public:
		void reset();
		void add(node_id t, node* nodes);
		node_id remove(node* nodes);
		bool is_empty();

	private:

		node_id t_first;
	};

	////////////////////////////////////////////////////////////////////////////////////
	////////////////////////////////////////////////////////////////////////////////////
	////////////////////////////////////////////////////////////////////////////////////

	int block_size;

	MyQueueBuf<node_id> Q_buf; // declaration should be before SearchTree and MyQueue's!
	MyQueue<node_id> Q0, Q1, Q2; // used for SearchTree::qD and SearchTree::qDD
	MyQueue<node_id> q_special;
	MyQueue<node_id> q_threepass;

	typedef MyListX<node_id> NodeList;
	//typedef MyList<node_id> NodeList;
	typedef DBlock<NodeList::P> NodeListBuf;
	
#ifdef IBFS_SPECIAL_ORPHANS_LIST
	typedef Buckets<OrphanNodeList> BucketsOrphans;
	#define buckets_orphans_buf nodes
#else
	typedef Buckets<NodeList> BucketsOrphans;
	#define buckets_orphans_buf &buckets_buf
#endif

	typedef Buckets<NodeList> BucketsMarked;
	#define buckets_marked_buf &buckets_buf

	typedef Buckets<NodeList> BucketsHoles;
	#define buckets_holes_buf &buckets_buf

	NodeListBuf buckets_buf;

	BucketsOrphans buckets_orphans;
	BucketsMarked buckets_marked;
	BucketsHoles buckets_holes;

	////////////////////////////////////////////////////////////////////////////////////
	////////////////////////////////////////////////////////////////////////////////////
	////////////////////////////////////////////////////////////////////////////////////

	int d_max_alloc;
	void alloc_level(int d)
	{
		if (d <= d_max_alloc) return;
		d_max_alloc = d;
		buckets_marked.alloc(d);
		buckets_orphans.alloc(d);
		buckets_holes.alloc(d);
	}

	struct SearchTree
	{
		SearchTree(Graph* _G, int s, BucketsOrphans& _buckets_orphans, BucketsMarked& _buckets_marked, BucketsHoles& _buckets_holes, NodeListBuf& _buckets_buf);
		~SearchTree() {}

		Graph* G;
		node* nodes; // = G->nodes
		arc *arcs; // G->arcs
		int D, DD; // DD=D+1 if this search tree is currently grown, and DD=D otherwise
		int num; // number of nodes in this tree
		tcaptype flow_local;
		node_id i_augment;

		MyQueue<node_id>* qD; // queue of active nodes at level D
		MyQueue<node_id>* qDD; // queue of active nodes at level DD
		int n_work;

		BucketsOrphans& buckets_orphans;
		BucketsMarked& buckets_marked;
		BucketsHoles& buckets_holes;
		NodeListBuf& buckets_buf;

		template <int s, int BASE> void grow_level();
		template <int s, int BASE> void relabel_orphan(node_id i);

		template <int s, int BASE> void discharge_hole(node_id i);
		template <int s> void remove_from_tree(node_id i);

		template <int s> captype augment_find_path_delta(node_id i0, captype delta, node_id* ilast=NULL);

		template <int s, int BASE> void augment_path_naive(node_id i0, captype delta);
		template <int s, int BASE> void augment_path(node_id i0, captype delta);

		template <int s, int BASE> void process_orphans();
		template <int s, int BASE> void process_orphans_three_passes();
	} T0, T1;
	SearchTree* _T[2];
	Graph* G;
	int s_cannotgrow;
	int maxflow_num;
	int n_aug;

	template <int BASE> void maxflow_init();
	template <int BASE> void maxflow_incremental_init();

	template <int BASE> void augment(node_id i, arc_id a, node_id j);
	template <int BASE> flowtype maxflow();


	void test_flow_maximality();
	void test_consistency();
};



inline int Graph::what_segment(node_id i)
{
	if (s_cannotgrow == 1) 
	{
		return (nodes[i].label > 0) ? 0 : 1;
	}
	else
	{
		return (nodes[i].label < 0) ? 1 : 0;
	}
}

inline int Graph::get_segment_size(int s)
{
		return _T[1-s]->num + ((s == s_cannotgrow) ? (node_num - T0.num - T1.num) : 0);
}




#define IBFS_BASE_IBFS_H_SECTION
#include IBFS_BASE_H
#undef IBFS_BASE_IBFS_H_SECTION







#ifdef IBFS_NAMESPACE
} // namespace IBFS_NAMESPACE
#endif













#endif
