#pragma warning( disable : 4624  )


//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////

#ifdef IBFS_BASE_GRAPH_SECTION // included from Graph in ibfs.h

	protected:

	node_id node_first;

	struct arc
	{
		captype			r_cap;
		arc_id			rev_shift;
		unsigned int	head : (NODE_ID_BIT_NUM - 1);
		unsigned int	is_rev_nonsaturated : 1;
	};


	///////////////////////////////////////////////////

	int BASE;

#endif

//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////


#ifdef IBFS_BASE_GRAPH_NODE_SECTION // included from Graph::node in ibfs.h

	unsigned int gh_is_fixed : 1;
	unsigned int gh_mate_flag : 1;
	union
	{
		struct
		{
			node_id gh_mate;
			flowtype gh_cost;
		};
		void* tmp_ptr;
	};

	node_id		component_prev, component_next;
	unsigned int tmp_ptr_swapped : 1;

	arc*			first;
	arc_id			degree;
	unsigned int	external_children : 1;
	union
	{
		uint64_t*		children;  // used if external_children = 1 (and the degree >= 64)
		uint64_t		_children; // used if external_children = 0 (and the degree < 64)
		size_t			tmp_degree; // used in init_graph()
	};

#endif

//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////

#ifdef IBFS_BASE_IBFS_H_SECTION // included from ibfs.h, after the definition of Graph


#endif

//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////

#ifdef IBFS_BASE_IBFS_CPP_SECTION // included from ibfs.cpp

// The .h file below should define the following macros for maintaining a tree structure:
//		RESET_CHILDREN(i)
//		_ADD_CHILD(i, arc_index)
//		_REMOVE_CHILD(i, arc_index)
//		_FOR_TREE_CHILDREN(i, a, arc_index, X)
// (Underscore in the name means that 'arc_index' is used instead of 'arc_id')

#include "tree_via_bits.h"


//**************************************************************************************************//  

#define NODE_NULL ((node_id)-1)
#define FOR_ALL_NODES(i) for (i=node_first; i!=NODE_NULL; i=nodes[i].component_next)

#define PARENT_NULL ((arc_id)-1)
#define HEAD(i, a) (nodes[i].first[a].head)

#define ADD_CHILD(i, a) _ADD_CHILD(i, ARC_INDEX(i, a))
#define REMOVE_CHILD(i, a) _REMOVE_CHILD(i, ARC_INDEX(i, a))
#define IS_CHILD(i, a) _IS_CHILD(i, ARC_INDEX(i, a))






#define REV_ARC(i, a) nodes[i].first[a].rev_shift
#define IS_NONSATURATED(i, a) (nodes[i].first[a].r_cap > 0)
#define IS_REV_NONSATURATED(i, a) (nodes[i].first[a].is_rev_nonsaturated)
#define GET_RCAP(i, a) nodes[i].first[a].r_cap
#define PUSH_FLOW(i, a, flow) { arc* aaa = nodes[i].first + a; arc* aaarev = nodes[aaa->head].first + aaa->rev_shift;\
	aaa->r_cap -= flow; aaarev->r_cap += flow;\
	aaa->is_rev_nonsaturated = (aaarev->r_cap > 0) ? 1 : 0;\
	aaarev->is_rev_nonsaturated = (aaa->r_cap > 0) ? 1 : 0; }



#define IS_VALID_ARC(i, a) (a != nodes[i].degree)
#define LAST_ARC(i) (nodes[i].degree)

#define FIRST_ARC(i) (0)
#define NEXT_ARC(a) ((a)+1)
#define FOR_ALL_ARCS(i, a) for (a=0; IS_VALID_ARC(i, a); a = (a) + 1)
#define _FOR_ALL_ARCS(i, a, arc_index) for (a=0, arc_index=0; IS_VALID_ARC(i, a); a = (a) + 1, arc_index ++)
#define FOR_REMAINING_ARCS(i, a) for ( ; IS_VALID_ARC(i, a); a = (a) + 1)
#define NODE_DEGREE(i) (nodes[i].degree)
#define ARC_INDEX(i, a) (a)







Graph::Graph(TmpGraph<captype>* g, unsigned int node_num_extra)
	: node_num(g->n), edge_num(0), node_num_max(g->n+node_num_extra), buf(256), maxflow_num(0), d_max_alloc(0),
	block_size(g->n/100+32),
	Q_buf(block_size),
	buckets_buf(32),
	timestamp(0),
	T0(this, 0, buckets_orphans, buckets_marked, buckets_holes, buckets_buf), T1(this, 1, buckets_orphans, buckets_marked, buckets_holes, buckets_buf)
{
	Q0.init();
	Q1.init();
	Q2.init();
	q_special.init();
	q_threepass.init();

	nodes = (node*) malloc(((size_t)(node_num_max+1))*sizeof(node));
	memset(nodes, 0, ((size_t)(node_num_max+1))*sizeof(node));
	arcs = (arc*) malloc(2*((size_t)g->m)*sizeof(arc));

	T0.nodes = T1.nodes = nodes;

	_T[0] = &T0; _T[1] = &T1;
	flow = 0;
	s_cannotgrow = 0;
	maxflow_num = 0;

	options.verbose = 0;
	init_graph(g);
}

Graph::~Graph()
{
	free(nodes);
	free(arcs);
}


void Graph::init_graph(TmpGraph<captype>* tmp_graph_undirected)
{
	if (!tmp_graph_undirected) return;

	int e;
	node_id i;
	node_id j;

	for (e=0; e<2*tmp_graph_undirected->m; e++) nodes[tmp_graph_undirected->edges[e]].degree ++;
	edge_num = tmp_graph_undirected->m;

	arc* a = arcs;
	for (i=0; i<node_num; i++)
	{
		nodes[i].first = a;
		a += nodes[i].degree;
		nodes[i].degree = 0;

		nodes[i].component_prev = i-1;
		nodes[i].component_next = i+1;
	}
	nodes[0].component_prev = nodes[node_num-1].component_next = NODE_NULL;
	node_first = 0;
	for (e=0; e<tmp_graph_undirected->m; e++)
	{
		i = tmp_graph_undirected->edges[2*e];
		j = tmp_graph_undirected->edges[2*e+1];
		a = nodes[i].first + nodes[i].degree;
		arc* arev = nodes[j].first + nodes[j].degree;
		captype w = tmp_graph_undirected->weights[e];
		a->r_cap = w;     arev->is_rev_nonsaturated = (a->r_cap > 0) ? 1 : 0;
		arev->r_cap = w;  a->is_rev_nonsaturated = (arev->r_cap > 0) ? 1 : 0;
		a->rev_shift    = nodes[j].degree ++;
		arev->rev_shift = nodes[i].degree ++;

		a->head = j;
		arev->head = i;

		nodes[i].gh_cost += w;
		nodes[j].gh_cost += w;
	}
	delete tmp_graph_undirected;

	unsigned int d_max = 0;
	for (i=0; i<node_num; i++)
	{
		unsigned int d = NODE_DEGREE(i);
		if (d_max < d) d_max = d;
		if (d <= 64) nodes[i].external_children = 0;
		else
		{
			nodes[i].external_children = 1;
			nodes[i].children = (uint64_t*) buf.Alloc((((d-1)>>6)+1) * sizeof(uint64_t));
		}
	}

	if (d_max <= 64) BASE = 0;
	else BASE = 1;
	if (options.verbose >= 1)
	{
		printf("%d nodes, %d edges, max degree=%d\n", node_num, edge_num, d_max);
	}
}

void Graph::add_tweights(node_id _i, tcaptype cap_source, tcaptype cap_sink)
{
	node* i = nodes + _i;

	tcaptype delta = i->excess;
	if (delta > 0) cap_source += delta;
	else           cap_sink   -= delta;
	flow += (cap_source < cap_sink) ? cap_source : cap_sink;
	i -> excess = cap_source - cap_sink;
}





#endif
