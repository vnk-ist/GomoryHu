
#ifdef IBFS_BASE_GRAPH_SECTION // included from Graph in ibfs.h

	//typedef unsigned int node_id;
	struct arc
	{
		captype			r_cap;
		arc_id			rev;
		unsigned int	head : (NODE_ID_BIT_NUM - 1);
		unsigned int	is_rev_nonsaturated : 1;
	};

	int BASE;

	struct TmpCapTypePair { TmpCapTypePair(captype _a, captype _b) : a(_a), b(_b) {} captype a, b; };
	TmpGraph<TmpCapTypePair>* tmp_graph;

#endif

//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////


#ifdef IBFS_BASE_GRAPH_NODE_SECTION // included from Graph::node in ibfs.h

	arc_id		first;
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


inline void Graph::add_tweights(node_id _i, tcaptype cap_source, tcaptype cap_sink)
{
	assert(_i >= 0 && _i < node_num);
	node* i = nodes + _i;

	tcaptype delta = i->excess;
	if (delta > 0) cap_source += delta;
	else           cap_sink -= delta;
	flow += (cap_source < cap_sink) ? cap_source : cap_sink;
	i->excess = cap_source - cap_sink;
}

inline void Graph::add_edge(node_id i, node_id j, captype cap, captype rev_cap)
{
	tmp_graph->AddEdge(i, j, TmpCapTypePair(cap, rev_cap));
	edge_num++;
}


inline Graph::captype Graph::get_rcap(node_id i, arc_id a)
{
	return arcs[a].r_cap;
}

inline Graph::captype Graph::get_rev_rcap(node_id i, arc_id a)
{
	//return arcs[REV_ARC(i, a)].r_cap;
	return arcs[arcs[a].rev].r_cap;
}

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
#define FOR_ALL_NODES(i) for (i=0; i<(unsigned int)node_num; i++)

#define PARENT_NULL ((arc_id)-1)
#define HEAD(i, a) arcs[a].head

#define ADD_CHILD(i, a) _ADD_CHILD(i, ARC_INDEX(i, a))
#define REMOVE_CHILD(i, a) _REMOVE_CHILD(i, ARC_INDEX(i, a))
#define IS_CHILD(i, a) _IS_CHILD(i, ARC_INDEX(i, a))



#define REV_ARC(i, a) arcs[a].rev
#define IS_NONSATURATED(i, a) (arcs[a].r_cap > 0)
#define IS_REV_NONSATURATED(i, a) (arcs[a].is_rev_nonsaturated)
#define GET_RCAP(i, a) arcs[a].r_cap
#define PUSH_FLOW(i, a, flow) { arc* aaa = arcs + (a); arc* aaarev = arcs + aaa->rev;\
	aaa->r_cap -= flow; aaarev->r_cap += flow;\
	aaa->is_rev_nonsaturated = (aaarev->r_cap > 0) ? 1 : 0;\
	aaarev->is_rev_nonsaturated = (aaa->r_cap > 0) ? 1 : 0; }



#define IS_VALID_ARC(i, a) (a != nodes[i+1].first)
#define LAST_ARC(i) (nodes[i+1].first)

#define FIRST_ARC(i) (nodes[i].first)
#define NEXT_ARC(a) ((a)+1)
#define FOR_ALL_ARCS(i, a) for (a=nodes[i].first; IS_VALID_ARC(i, a); a = (a) + 1)
#define _FOR_ALL_ARCS(i, a, arc_index) for (a=nodes[i].first, arc_index=0; IS_VALID_ARC(i, a); a = (a) + 1, arc_index ++)
#define FOR_REMAINING_ARCS(i, a) for ( ; IS_VALID_ARC(i, a); a = (a) + 1)
#define NODE_DEGREE(i) ((unsigned int)(LAST_ARC(i) - FIRST_ARC(i)))
#define ARC_INDEX(i, a) ((a) - nodes[i].first)






Graph::Graph(unsigned int _node_num, unsigned int edge_num_max, unsigned int node_num_extra)
	: node_num(_node_num), edge_num(0), node_num_max(node_num+node_num_extra), buf(256), maxflow_num(0), d_max_alloc(0),
	block_size(node_num/100+32),
	Q_buf(block_size),
	buckets_buf(32),
	timestamp(0),
	T0(this, 0, buckets_orphans, buckets_marked, buckets_holes, buckets_buf), T1(this, 1, buckets_orphans, buckets_marked, buckets_holes, buckets_buf)
{
	Q0.init(&Q_buf);
	Q1.init(&Q_buf);
	Q2.init(&Q_buf);
	q_special.init(&Q_buf);
	q_threepass.init(&Q_buf);

	nodes = (node*) malloc(((size_t)(node_num_max+1))*sizeof(node));
	memset(nodes, 0, ((size_t)node_num+1)*sizeof(node));
	arcs = (arc*) malloc(2*((size_t)edge_num_max)*sizeof(arc));
	tmp_graph = new TmpGraph<TmpCapTypePair>(node_num, edge_num_max);

	T0.nodes = T1.nodes = nodes;
	T0.arcs = T1.arcs = arcs;

	_T[0] = &T0; _T[1] = &T1;
	flow = 0;
	s_cannotgrow = 0;
	maxflow_num = 0;
}

Graph::Graph(TmpGraph<captype>* g, unsigned int node_num_extra)
	: node_num(g->n), edge_num(0), node_num_max(g->n + node_num_extra), buf(256), maxflow_num(0), d_max_alloc(0),
	block_size(g->n / 100 + 32),
	Q_buf(block_size),
	buckets_buf(32),
	timestamp(0),
	T0(this, 0, buckets_orphans, buckets_marked, buckets_holes, buckets_buf), T1(this, 1, buckets_orphans, buckets_marked, buckets_holes, buckets_buf),
	tmp_graph(NULL)
{
	Q0.init(&Q_buf);
	Q1.init(&Q_buf);
	Q2.init(&Q_buf);
	q_special.init(&Q_buf);
	q_threepass.init(&Q_buf);

	nodes = (node*)malloc(((size_t)(node_num_max + 1)) * sizeof(node));
	memset(nodes, 0, ((size_t)node_num + 1) * sizeof(node));
	arcs = (arc*)malloc(2 * ((size_t)g->m) * sizeof(arc));

	T0.nodes = T1.nodes = nodes;
	T0.arcs = T1.arcs = arcs;

	_T[0] = &T0; _T[1] = &T1;
	flow = 0;
	s_cannotgrow = 0;
	maxflow_num = 0;
	init_graph(g);
}


Graph::~Graph()
{
	if (tmp_graph) delete tmp_graph;
	free(nodes);
	free(arcs);
}





void Graph::init_graph(TmpGraph<captype>* tmp_graph_undirected)
{
	if (!tmp_graph && !tmp_graph_undirected) return;

	locate_arc_i = (node_id)-1;
	locate_arc_a = (arc_id)-1;

	int e;
	node_id i, j;
	if (tmp_graph)
	{
		for (e=0; e<2*tmp_graph->m; e++) nodes[tmp_graph->edges[e]].parent ++;
		edge_num = tmp_graph->m;
	}
	else
	{
		for (e=0; e<2*tmp_graph_undirected->m; e++) nodes[tmp_graph_undirected->edges[e]].parent ++;
		edge_num = tmp_graph_undirected->m;
	}
	arc_id a = 0;
	FOR_ALL_NODES(i)
	{
		nodes[i].first = a;
		a += nodes[i].parent;
		nodes[i].parent = 0;
	}
	nodes[i].first = a;

	if (tmp_graph)
	{
		for (e=0; e<tmp_graph->m; e++)
		{
			i = tmp_graph->edges[2*e];
			j = tmp_graph->edges[2*e+1];
			a = nodes[i].first + (nodes[i].parent ++);
			arc_id arev = nodes[j].first + (nodes[j].parent ++);
			arcs[a].r_cap = tmp_graph->weights[e].a;     arcs[arev].is_rev_nonsaturated = (arcs[a].r_cap > 0) ? 1 : 0;
			arcs[arev].r_cap = tmp_graph->weights[e].b;  arcs[a].is_rev_nonsaturated = (arcs[arev].r_cap > 0) ? 1 : 0;
			arcs[a].rev     = arev;
			arcs[arev].rev = a;

			arcs[a].head = j;
			arcs[arev].head = i;
		}
		delete tmp_graph;
		tmp_graph = NULL;
	}
	else
	{
		for (e=0; e<tmp_graph_undirected->m; e++)
		{
			i = tmp_graph_undirected->edges[2*e];
			j = tmp_graph_undirected->edges[2*e+1];
			a = nodes[i].first + (nodes[i].parent ++);
			arc_id arev = nodes[j].first + (nodes[j].parent ++);
			arcs[a].r_cap = tmp_graph_undirected->weights[e];     arcs[arev].is_rev_nonsaturated = (arcs[a].r_cap > 0) ? 1 : 0;
			arcs[arev].r_cap = tmp_graph_undirected->weights[e];  arcs[a].is_rev_nonsaturated = (arcs[arev].r_cap > 0) ? 1 : 0;
			arcs[a].rev     = arev;
			arcs[arev].rev = a;

			arcs[a].head = j;
			arcs[arev].head = i;
		}
		delete tmp_graph_undirected;
	}

	unsigned int d_max = 0;
	FOR_ALL_NODES(i)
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


Graph::arc_id Graph::locate_arc(node_id i, node_id j)
{
	if (locate_arc_i != i)
	{
		locate_arc_i = i; locate_arc_a = nodes[i].first;
	}
	FOR_REMAINING_ARCS(i, locate_arc_a)
	{
		if (HEAD(i, locate_arc_a) == j)
		{
			return locate_arc_a++;
		}
	}
	FOR_ALL_ARCS(i, locate_arc_a)
	{
		if (HEAD(i, locate_arc_a) == j)
		{
			return locate_arc_a++;
		}
	}
	printf("cannot locate arc (%d,%d)\n", i, j);
	exit(1);
}


#endif
