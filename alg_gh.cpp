
#include <stdio.h>
#include <stdlib.h>
#include <iostream>
#include <vector>
#include <algorithm>
#include "gomory_hu.h"
#include "ordering.h"

#define IBFS_NAMESPACE GH
#define IBFS_BASE_H "BASE/base_gh.h"
#include "IBFS/ibfs.cpp"

using namespace GH;

extern int maxflow_total_num;
extern double maxflow_time;
extern double maxflow_total_node_num;
extern double maxflow_total_edge_num;




class AlgGH : Graph
{
public:
	AlgGH(TmpGraph<GH_REAL>* input);
	~AlgGH();
	// returns root of the computed tree
	int Solve(int* parents, GH_REAL* cut_costs, GomoryHu::Options& options);

private:

	struct Component
	{
		Component* prev;
		int gh_nonfixed_num;
		node_id terminals[2];
		node_id first_HEAVIEST;
	};
	Component* get_current_component() { return current_component; }
	void set_current_component(Component* C);
	void delete_current_component(TmpGraph<flowtype>& tree);
	Component* split_component(int s, node_id* xptr, node_id* yptr);

	void get_nonfixed_nodes_DIST();
	void init_nonfixed_nodes_DIST();
	void get_nonfixed_nodes_HEAVIEST();
	void init_nonfixed_nodes_HEAVIEST();

	///////////////////////////////////////////////////
	struct TmpNodeX
	{
		node_id i;
		tcaptype c;
	};
	struct TmpNodeY
	{
		node_id i;
		tcaptype c;
		void* orig_data;
	};
	struct MyComponent : Component
	{
		node_id	first;
		int			node_num, edge_num;
		int			num0, num1;
		int			n_work0, n_work1;
		int			D0, D1;
		flowtype	flow;

		int s_cannotgrow;
		MyQueue<node_id> q_active, q_special;
	};
	DBlock<MyComponent> components_buf;
	MyComponent* current_component;
	Block<TmpNodeX> tmp_buf_x;
	Block<TmpNodeY> tmp_buf_y;
	GomoryHu::Options gh_options;
	unsigned int* dist[2];
	GH_REAL INFTY;
	Ordering<node_id> ordering_HEAVIEST;

	node_id first_free_node;
	void init_alloc_nodes();
	node_id alloc_node();
	void dealloc_node(node_id i);

	void remove_arc(node_id i, arc_id a);
};


AlgGH::AlgGH(TmpGraph<GH_REAL>* input)
	: Graph(input, 64), components_buf(16), tmp_buf_x(64), tmp_buf_y(64)
{
	current_component = components_buf.New();
	current_component->node_num = node_num;
	current_component->first = 0;
	current_component->flow = flow;
	current_component->terminals[0] = current_component->terminals[1] = NODE_NULL;
	init_alloc_nodes();
	dist[0] = dist[1] = NULL;
}

AlgGH::~AlgGH()
{
	if (dist[0]) { delete [] dist[0]; delete [] dist[1]; }
}

void AlgGH::set_current_component(Component* _C)
{
	MyComponent* C = (MyComponent*)_C;
	if (current_component == C) return;
	if (current_component)
	{
		q_special.move_to(current_component->q_special);
		current_component->s_cannotgrow = s_cannotgrow;
		_T[1-s_cannotgrow]->qDD->move_to(current_component->q_active);
		_T[s_cannotgrow]->qDD->destruct();
		current_component->flow = flow;
		current_component->n_work0 = T0.n_work; current_component->n_work1 = T1.n_work;
		current_component->num0 = T0.num; current_component->num1 = T1.num;
		current_component->D0 = T0.DD; current_component->D1 = T1.DD;
	}
	current_component = C;
	current_component->q_special.move_to(q_special);
	q_special.init(&Q_buf);
	s_cannotgrow = C->s_cannotgrow;
	current_component->q_active.move_to(*_T[1-s_cannotgrow]->qDD);
	_T[1-s_cannotgrow]->qDD->init(&Q_buf);
	node_num = current_component->node_num;
	edge_num = current_component->edge_num;
	flow = C->flow;
	T0.n_work = C->n_work0; T1.n_work = C->n_work1;
	T0.num = C->num0; T1.num = C->num1;
	T0.D = T0.DD = C->D0; T1.D = T1.DD = C->D1;
	node_first = C->first;
}



void AlgGH::delete_current_component(TmpGraph<flowtype>& tree)
{
	assert(current_component->gh_nonfixed_num == 1);
	node_id i, j, root = NODE_NULL;

	FOR_ALL_NODES(i)
	{
		if (!nodes[i].gh_is_fixed) { root = i; break; }
	}

	i = current_component->first;
	while (i != NODE_NULL)
	{
		if (nodes[i].gh_is_fixed)
		{
			node_id m = nodes[i].gh_mate;
			if (nodes[i].gh_mate_flag == 0) { nodes[m].gh_mate_flag = 1; nodes[m].gh_mate = root; }
			else tree.AddEdge(root, m, nodes[i].gh_cost);
		}
		j = nodes[i].component_next;
		dealloc_node(i);
		i = j;
	}

	q_special.destruct();
	Q0.destruct();
	Q1.destruct();
	Q2.destruct();
	current_component = NULL;
}

inline void AlgGH::init_alloc_nodes()
{
	if (node_num == node_num_max) { first_free_node = NODE_NULL; return; }
	node_id i = first_free_node = node_num;
	for ( ; i<node_num_max-1; i++) nodes[i].component_next = i+1;
	nodes[i].component_next = NODE_NULL;
}

inline AlgGH::node_id AlgGH::alloc_node()
{
	node_id i;
	if (first_free_node == NODE_NULL)
	{
		i = first_free_node = node_num_max;
		node_num_max = (int)(1.5*node_num_max) + 1;
		T0.nodes = T1.nodes = nodes = (node*) realloc(nodes, node_num_max*sizeof(node));
		for ( ; i<node_num_max-1; i++) nodes[i].component_next = i+1;
		nodes[i].component_next = NODE_NULL;
	}
	i = first_free_node;
	first_free_node = nodes[first_free_node].component_next;

	nodes[i].excess = 0;
	nodes[i].is_marked = 0;
	nodes[i].parent_flag = 0;
	nodes[i].timestamp = 0;
	nodes[i].parent = PARENT_NULL;
	nodes[i].label = 0;
	RESET_CHILDREN(i);

	return i;
}

inline void AlgGH::dealloc_node(node_id i)
{
	nodes[i].component_next = first_free_node;
	first_free_node = i;
}















//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////////////////

inline void AlgGH::remove_arc(node_id i, arc_id a)
{
	int d = nodes[i].degree - 1;
	node_id j = HEAD(i, d);
	bool is_child = false;
	if (IS_CHILD(i, d))
	{
		REMOVE_CHILD(i, d);
		is_child = true;
	}

	nodes[i].degree --;

	if (d < 64 && nodes[i].external_children)
	{
		nodes[i].external_children = 0;
		nodes[i]._children = *nodes[i].children;
	}

	if (a == nodes[i].degree)
	{
		if (nodes[i].parent == a) { nodes[i].parent = PARENT_NULL; nodes[i].parent_flag = 0; }
		return;
	}

	nodes[i].first[a] = nodes[i].first[nodes[i].degree];
	j = HEAD(i, a);
	nodes[j].first[REV_ARC(i, a)].rev_shift = a;

	/////////////////////////////////////////////////

	nodes[i].parent_flag = 0;
	if (nodes[i].parent == a) nodes[i].parent = PARENT_NULL;
	int s = (nodes[i].label > 0) ? 1 : 0;
	if (is_child)
	{
		ADD_CHILD(i, a);
	}
	else if (nodes[i].parent == d)
	{
		nodes[i].parent = a;
	}
}


AlgGH::Component* AlgGH::split_component(int s, node_id* xptr, node_id* yptr)
{
	int sign = 2*s - 1;
#define THIS_SEGMENT(i) (what_segment(i) == s)

	node_id i;
	arc_id a;

	MyComponent* C = components_buf.New();
	C->flow = flow;
	C->n_work0 = T0.n_work; C->n_work1 = T1.n_work;
	C->D0 = T0.DD; C->D1 = T1.DD;
	C->node_num = C->edge_num = C->num0 = C->num1 = 0;

	node_id component_last = C->first = NODE_NULL;
	C->q_special.init();

	int num_x = 0, num_y = 0;
	int arc_num_x = 0, arc_num_xy = 0;

	MyQueue<node_id> q;
	q.init(&Q_buf);



	while (q_special.size() > 0)
	{
		i = q_special.remove_from_front();
		assert(nodes[i].is_marked);
		if (THIS_SEGMENT(i))
		{
			q.add(i);
		}
		else
		{
			nodes[i].is_marked = 0;
		}
	}

	MyQueue<node_id>::Iterator Q(q);
	while (Q.size() > 0)
	{
		i = Q.get_from_front();
		tcaptype sum = 0;
		FOR_ALL_ARCS(i, a)
		{
			node_id j = HEAD(i, a);
			if (THIS_SEGMENT(j))
			{
				if (!nodes[j].is_marked)
				{
					q.add(j);
					nodes[j].is_marked = 1;
				}
				arc_num_x ++;
			}
			else
			{
				// boundary edge
				arc_id arev = REV_ARC(i, a);
				captype w = (s == 0) ? GET_RCAP(j, arev) : GET_RCAP(i, a);

				remove_arc(i, a);
				remove_arc(j, arev);
				a --;

				sum += w;
				if (yptr)
				{
					if (!nodes[j].tmp_ptr_swapped)
					{
						nodes[j].tmp_ptr_swapped = 1;
						TmpNodeY* t = tmp_buf_y.New();
						t->i = j;
						t->c = w;
						t->orig_data = nodes[j].tmp_ptr;
						nodes[j].tmp_ptr = t;
						num_y ++;
					}
					else
					{
						TmpNodeY* t = (TmpNodeY*) nodes[j].tmp_ptr;
						t->c += w;
					}
				}
				arc_num_xy ++;
			}
		}
		if (xptr && sum != 0)
		{
			TmpNodeX* t = tmp_buf_x.New();
			t->i = i;
			t->c = sum;
			num_x ++;
		}
	}

	C->q_active.init();
	if (s == s_cannotgrow)
	{
		C->s_cannotgrow = s;
		C->q_active.init(&Q_buf);
		while (_T[1 - s]->qD->size() > 0)
		{
			i = _T[1 - s]->qD->remove_from_front();
			if (nodes[i].is_marked) C->q_active.add(i);
		}
	}
	else
	{
		C->s_cannotgrow = 0;
		MyQueue<node_id> qtmp;
		_T[s]->qD->move_to(qtmp);
		_T[s]->qD->init(&Q_buf);
		while (qtmp.size() > 0)
		{
			i = qtmp.remove_from_front();
			if (!nodes[i].is_marked) _T[s]->qD->add(i);
		}
		qtmp.destruct();
	}

	if (gh_options.gh_st_select == 0)
	{
		ordering_HEAVIEST.InitSplit(current_component->first_HEAVIEST);
	}
		
	while (q.size() > 0)
	{
		i = q.remove_from_front();
		if (gh_options.gh_st_select == 0)
		{
			if (!nodes[i].gh_is_fixed) ordering_HEAVIEST.Move(i, [&](int j) { return nodes[j].is_marked; } );
		}

		nodes[i].is_marked = 0;
		if (nodes[i].component_prev == NODE_NULL) node_first = current_component->first = nodes[i].component_next;
		else nodes[nodes[i].component_prev].component_next = nodes[i].component_next;
		if (nodes[i].component_next != NODE_NULL) nodes[nodes[i].component_next].component_prev = nodes[i].component_prev;
		nodes[i].component_prev = component_last;
		if (component_last == NODE_NULL) component_last = C->first = i;
		else nodes[component_last].component_next = i;
		component_last = i;

		///////////////////////////////////////////////////////////////////////////////////////////////
		///////////////////////////////////////////////////////////////////////////////////////////////
		///////////////////////////////////////////////////////////////////////////////////////////////
		if (!nodes[i].gh_is_fixed)
		{
			current_component->gh_nonfixed_num --;
		}
		///////////////////////////////////////////////////////////////////////////////////////////////
		///////////////////////////////////////////////////////////////////////////////////////////////
		///////////////////////////////////////////////////////////////////////////////////////////////


		C->node_num ++;
		if      (nodes[i].label < 0) C->num0 ++;
		else if (nodes[i].label > 0) C->num1 ++;
	}
	if (gh_options.gh_st_select == 0)
	{
		ordering_HEAVIEST.FinishSplit(current_component->first_HEAVIEST, C->first_HEAVIEST);
	}
	node_num -= C->node_num;
	current_component->node_num = node_num;
	edge_num -= arc_num_x / 2 + arc_num_xy;
	C->edge_num = arc_num_x / 2;
	T0.num -= C->num0; T1.num -= C->num1;
	if (component_last != NODE_NULL) nodes[component_last].component_next = NODE_NULL;

	if (xptr)
	{
		current_component->node_num ++;
		node_id u = alloc_node();
		*xptr = u;
		nodes[u].first = (arc*) buf.Alloc(num_x*sizeof(arc));
		nodes[u].degree = 0;
		nodes[u].gh_is_fixed = 1;
		TmpNodeX* t;
		for (t=tmp_buf_x.ScanFirst(); t; t=tmp_buf_x.ScanNext())
		{
			if (t->c == 0) continue;
			arc* a = nodes[t->i].first + nodes[t->i].degree;
			arc* arev = nodes[u].first + nodes[u].degree;
			if (s == 0)
			{
				a->r_cap = 0; arev->is_rev_nonsaturated = 0;
				arev->r_cap = t->c; a->is_rev_nonsaturated = 1;
			}
			else
			{
				a->r_cap = t->c; arev->is_rev_nonsaturated = 1;
				arev->r_cap = 0; a->is_rev_nonsaturated = 0;
			}
			a->rev_shift = nodes[u].degree ++;
			arev->rev_shift = nodes[t->i].degree ++;
			a->head = u;
			arev->head = t->i;
			C->edge_num ++;
		}
		tmp_buf_x.Reset();

		if (nodes[u].degree >= 64)
		{
			int d = nodes[u].degree;
			nodes[u].external_children = 1;
			nodes[u].children = (uint64_t*) buf.Alloc((((d-1)>>6)+1) * sizeof(uint64_t));
			BASE = 1;
			RESET_CHILDREN(u);
		}

		if (C->first != NODE_NULL) nodes[C->first].component_prev = u;
		nodes[u].component_next = C->first;
		nodes[u].component_prev = NODE_NULL;
		C->first = u;
	}

	if (yptr)
	{
		C->node_num ++;
		node_id u = alloc_node();
		*yptr = u;
		nodes[u].first = (arc*) buf.Alloc(num_y*sizeof(arc));
		nodes[u].degree = 0;
		nodes[u].gh_is_fixed = 1;
		TmpNodeY* t;
		for (t=tmp_buf_y.ScanFirst(); t; t=tmp_buf_y.ScanNext())
		{
			nodes[t->i].tmp_ptr_swapped = 0;
			nodes[t->i].tmp_ptr = t->orig_data;
			if (t->c == 0) continue;
			arc* a = nodes[t->i].first + nodes[t->i].degree;
			arc* arev = nodes[u].first + nodes[u].degree;
			if (s == 0)
			{
				a->r_cap = t->c; arev->is_rev_nonsaturated = 1;
				arev->r_cap = 0; a->is_rev_nonsaturated = 0;
			}
			else
			{
				a->r_cap = 0; arev->is_rev_nonsaturated = 0;
				arev->r_cap = t->c; a->is_rev_nonsaturated = 1;
			}
			a->rev_shift = nodes[u].degree ++;
			arev->rev_shift = nodes[t->i].degree ++;
			a->head = u;
			arev->head = t->i;
		}
		edge_num += nodes[u].degree;
		tmp_buf_y.Reset();

		if (nodes[u].degree >= 64)
		{
			int d = nodes[u].degree;
			nodes[u].external_children = 1;
			nodes[u].children = (uint64_t*) buf.Alloc((((d-1)>>6)+1) * sizeof(uint64_t));
			BASE = 1;
			RESET_CHILDREN(u);
		}

		if (current_component->first != NODE_NULL) nodes[current_component->first].component_prev = u;
		nodes[u].component_next = current_component->first;
		nodes[u].component_prev = NODE_NULL;
		current_component->first = u;
	}

	nodes[*xptr].gh_mate = *yptr; nodes[*xptr].gh_mate_flag = 0;
	nodes[*yptr].gh_mate = *xptr; nodes[*yptr].gh_mate_flag = 0;
	nodes[*xptr].gh_cost = nodes[*yptr].gh_cost = flow;

	current_component->edge_num = edge_num;

	//maxflow_num = 0;
	return C;
}

void AlgGH::init_nonfixed_nodes_HEAVIEST()
{
	node_id i;
	std::vector<int> V(node_num);
	for (i=0; i<node_num; i++) V[i] = i;
	sort( V.begin(),V.begin()+node_num, [&](int i,int j)
		{return (nodes[i].gh_cost > nodes[j].gh_cost);}
	);

	ordering_HEAVIEST.Init(node_num, node_num-2, V.begin()+2);

	node_id* I = current_component->terminals;
	I[0] = V[0];
	I[1] = V[1];
	current_component->first_HEAVIEST = (node_num > 2) ? V[2] : -1;

	INFTY = nodes[I[0]].gh_cost + 1;
}

void AlgGH::get_nonfixed_nodes_HEAVIEST()
{
	node_id* I = current_component->terminals;
	if (!nodes[I[0]].gh_is_fixed && !nodes[I[1]].gh_is_fixed) return;

	int s_fixed = (nodes[I[0]].gh_is_fixed) ? 0 : 1;
	assert(!nodes[I[1-s_fixed]].gh_is_fixed);
	I[s_fixed] = current_component->first_HEAVIEST;
	ordering_HEAVIEST.RemoveFirst(I[s_fixed], current_component->first_HEAVIEST);
}

void AlgGH::init_nonfixed_nodes_DIST()
{
	if (current_component->gh_nonfixed_num < 2) return;

	node_id i;
	arc_id a;

	GH_REAL W[2];
	node_id* I = current_component->terminals;
	I[0] = I[1] = NODE_NULL;

	FOR_ALL_NODES(i)
	{
		if (nodes[i].gh_is_fixed) continue;
		GH_REAL w = nodes[i].gh_cost;
		if (I[0] == NODE_NULL || w > W[0])
		{
			I[1] = I[0]; W[1] = W[0]; I[0] = i; W[0] = w; 
		}
		else if (I[1] == NODE_NULL || w > W[1])
		{
			I[1] = i; W[1] = w;
		}
	}
	INFTY = W[0] + 1;

	MyQueue<node_id> q;
	q.init(&Q_buf);

	int s;
	for (s=0; s<2; s++)
	{
		dist[s] = new unsigned int[node_num];
		for (i=0; i<node_num; i++) dist[s][i] = node_num;
		i = I[s];
		dist[s][i] = 0;
		q.add(i);
		while (q.size() > 0)
		{
			i = q.remove_from_front();
			FOR_ALL_ARCS(i, a)
			{
				node_id j = HEAD(i, a);
				if (dist[s][j] < node_num) continue;
				dist[s][j] = dist[s][i] + 1;
				q.add(j);
			}
		}
	}
}

void AlgGH::get_nonfixed_nodes_DIST()
{
	node_id* I = current_component->terminals;
	if (!nodes[I[0]].gh_is_fixed && !nodes[I[1]].gh_is_fixed) return;

	int s_fixed = (nodes[I[0]].gh_is_fixed) ? 0 : 1;
	assert(!nodes[I[1-s_fixed]].gh_is_fixed);
	nodes[I[1-s_fixed]].gh_is_fixed = 1;

	MyQueue<node_id> q;
	q.init(&Q_buf);

	arc_id a;
	node_id i, j;
	node_id last1 = I[s_fixed], last2 = NODE_NULL;
	q.add(last1);
	nodes[last1].tmp_ptr_swapped = 1;

	node_id t = NODE_NULL;
	unsigned int* DIST = (gh_options.gh_st_select == 2) ? dist[1-s_fixed] : NULL;

	MyQueue<node_id>::Iterator Q(q);
	while ( 1 )
	{
		i = Q.get_from_front();
		FOR_ALL_ARCS(i, a)
		{
			j = HEAD(i, a);
			if (nodes[j].tmp_ptr_swapped) continue;
			nodes[j].tmp_ptr_swapped = 1;
			q.add(j);
			last2 = j;

			if (!nodes[j].gh_is_fixed)
			{
				if (t == NODE_NULL) { t = j; continue; }
				if (DIST)
				{
					if (DIST[t] > DIST[j]) { t = j; continue; }
					if (DIST[t] < DIST[j]) continue;
				}
				if (nodes[t].gh_cost < nodes[j].gh_cost) t = j;
			}
		}
		if (i == last1)
		{
			if (t != NODE_NULL || last2 == NODE_NULL) break;
			last1 = last2;
			last2 = NODE_NULL;
		}
	}
	MyQueue<node_id>::Iterator P(q);
	while (P.size() > 0)
	{
		i = P.get_from_front();
		nodes[i].tmp_ptr_swapped = 0;
	}
	q.reset();

	if (t == NODE_NULL)
	{
		FOR_ALL_NODES(i)
		{
			if (!nodes[i].gh_is_fixed)
			{
				t = i;
				break;
			}
		}
	}
	nodes[I[1-s_fixed]].gh_is_fixed = 0;
	I[s_fixed] = t;
}



int AlgGH::Solve(int* parents, GH_REAL* cut_costs, GomoryHu::Options& _gh_options)
{
	gh_options = _gh_options;
	options = gh_options.maxflow_options;
	TmpGraph<Graph::flowtype> tree(node_num, node_num-1);

	memset(cut_costs, 0, node_num*sizeof(GH_REAL));
	maxflow(); // dummy call, no sources or sinks yet
	Component* Clast = get_current_component();
	Clast->prev = NULL;
	Clast->gh_nonfixed_num = node_num;
	if (gh_options.gh_st_select == 0) init_nonfixed_nodes_HEAVIEST();
	else                              init_nonfixed_nodes_DIST();
	while (Clast)
	{
		set_current_component(Clast);
		if (Clast->gh_nonfixed_num <= 1)
		{
			Clast = Clast->prev;
			delete_current_component(tree);
			continue;
		}
		Graph::node_id i, j, x, y;
		if (gh_options.gh_st_select == 0) get_nonfixed_nodes_HEAVIEST();
		else                              get_nonfixed_nodes_DIST();
		i = current_component->terminals[0];
		j = current_component->terminals[1];
		add_tweights(i, INFTY, 0); mark_node(i);
		add_tweights(j, 0, INFTY); mark_node(j);

		maxflow_total_num ++; maxflow_total_node_num += node_num; maxflow_total_edge_num += edge_num;
		double T = get_time();
		Graph::flowtype flow = maxflow();
		maxflow_time += get_time() - T;

		int n0 = get_segment_size(0), n1 = get_segment_size(1);
		int s = (n0 < n1) ? 0 : 1;
		int nonfixed_num_old = Clast->gh_nonfixed_num;
		if (s == 0) mark_node(i);
		else        mark_node(j);
		AlgGH::Component* C = split_component(s, &x, &y);
		C->gh_nonfixed_num = nonfixed_num_old - Clast->gh_nonfixed_num;
		C->prev = Clast;
		Clast = C;
		if (s == 0)
		{
			C->terminals[0] = i;
			C->terminals[1] = x;
			current_component->terminals[0] = y;
			add_tweights(j, 0, -INFTY); mark_node(j);
			add_tweights(y, -flow, 0);  mark_node(y);
			set_current_component(C);
			add_tweights(i, -INFTY, 0); mark_node(i);
			add_tweights(x, 0, -flow);  mark_node(x);
		}
		else
		{
			current_component->terminals[1] = y;
			C->terminals[0] = x;
			C->terminals[1] = j;
			add_tweights(i, -INFTY, 0); mark_node(i);
			add_tweights(y, 0, -flow);  mark_node(y);
			set_current_component(C);
			add_tweights(j, 0, -INFTY); mark_node(j);
			add_tweights(x, -flow, 0);  mark_node(x);
		}
		if (((MyComponent*)Clast)->node_num > ((MyComponent*)Clast->prev)->node_num)
		{
			C = Clast->prev;
			Clast->prev = C->prev;
			C->prev = Clast;
			Clast = C;
		}
	}

	return tree.ConvertTree(parents, cut_costs);
}



//////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////////////////



void GomoryHu::SolveGH(int* parents, GH_REAL* cut_costs)
{
	AlgGH g(input);
	input = NULL;
	root = g.Solve(parents, cut_costs, options);
}
