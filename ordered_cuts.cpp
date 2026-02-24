
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <iostream>
#include <vector>
#include <algorithm>
#include "gomory_hu.h"
#include "ordered_cuts.h"

#define IBFS_NAMESPACE OC
#define IBFS_BASE_H "BASE/base_oc.h"
#include "IBFS/ibfs.cpp"

using namespace OC;





extern int maxflow_total_num;
extern double maxflow_time;
extern double maxflow_total_node_num;
extern double maxflow_total_edge_num;

extern double GH_total_node_num;
extern double GH_total_edge_num;


OrderedCuts::OrderedCuts(TmpGraph<GH_REAL>* input)
	: Graph(input),	components_buf(16)
{
	current_component = components_buf.New();
	current_component->first = 0;
	current_component->node_num = node_num;
	current_component->edge_num = edge_num;
	node_num_orig = node_num;
}

OrderedCuts::~OrderedCuts()
{
}


inline void OrderedCuts::mark_node_in_C(node_id i, MyComponent* C)
{
	if (nodes[i].is_marked) return;
	nodes[i].is_marked = 1;
	C->q_special.add(i);
}



void OrderedCuts::set_current_component(Component* _C)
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



void OrderedCuts::delete_current_component()
{
	q_special.destruct();
	Q0.destruct();
	Q1.destruct();
	Q2.destruct();
	current_component = NULL;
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

inline void OrderedCuts::remove_arc(node_id i, arc_id a)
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

	if (d <= 64 && nodes[i].external_children)
	{
		assert(d == 64);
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


OrderedCuts::Component* OrderedCuts::split_component(int s, node_id i_eliminate)
{
	int sign = 2*s - 1;
#define THIS_SEGMENT(i) (what_segment(i) == s)

	node_id i, j;
	arc_id a;

	set_seeds(s);

	MyComponent* C = components_buf.New();
	if (s == 0)
	{
		C->flow = 0;
	}
	else
	{
		C->flow = flow;
		current_component->flow = flow = 0;
	}
	C->n_work0 = T0.n_work; C->n_work1 = T1.n_work;
	C->D0 = T0.DD; C->D1 = T1.DD;
	C->node_num = C->edge_num = C->num0 = C->num1 = 0;

	C->source_seed_first = NODE_NULL;
	node_id component_last = C->first = NODE_NULL;
	C->q_special.init();
	C->q_special.init(&Q_buf);

	int num_x = 0, num_y = 0;
	int arc_num_x = 0, arc_num_xy = 0;

	MyQueue<node_id> q;
	q.init(&Q_buf);

	while (q_special.size() > 0)
	{
		i = q_special.remove_from_front();
		assert(nodes[i].is_marked);
		nodes[i].is_marked = 0;
		if (THIS_SEGMENT(i))
		{
			q.add(i);
			nodes[i].split_flag = 1;
		}
	}

	MyQueue<node_id>::Iterator Q(q);
	while (Q.size() > 0)
	{
		i = Q.get_from_front();
		FOR_ALL_ARCS(i, a)
		{
			j = HEAD(i, a);
			if (THIS_SEGMENT(j))
			{
				if (!nodes[j].split_flag)
				{
					q.add(j);
					nodes[j].split_flag = 1;
				}
				arc_num_x ++;
			}
			else
			{
				// boundary edge
				arc_id arev = REV_ARC(i, a);
				captype w = (s == 0) ? GET_RCAP(j, arev) : GET_RCAP(i, a);
				if (s == 0)
				{
					nodes[i].excess += w;
					mark_node_in_C(i, C);
				}
				else
				{
					nodes[j].excess += w;
					mark_node(j);
					if (nodes[j].excess > 0) add_to_source_seeds(j, current_component);
				}

				remove_arc(i, a);
				remove_arc(j, arev);
				a --;

				arc_num_xy ++;
			}
		}
	}

	C->q_active.init();
	unsigned int i_eliminate_flag;
	if (s == s_cannotgrow)
	{
		C->s_cannotgrow = s;
		C->q_active.init(&Q_buf);
		if (i_eliminate != NODE_NULL) { i_eliminate_flag = nodes[i_eliminate].split_flag; nodes[i_eliminate].split_flag = 0; }
		while (_T[1 - s]->qD->size() > 0)
		{
			i = _T[1 - s]->qD->remove_from_front();
			if (nodes[i].split_flag) C->q_active.add(i);
		}
		if (i_eliminate != NODE_NULL) nodes[i_eliminate].split_flag = i_eliminate_flag;
	}
	else
	{
		C->s_cannotgrow = 0;
		MyQueue<node_id> qtmp;
		_T[s]->qD->move_to(qtmp);
		_T[s]->qD->init(&Q_buf);
		if (i_eliminate != NODE_NULL) { i_eliminate_flag = nodes[i_eliminate].split_flag; nodes[i_eliminate].split_flag = 1; }
		while (qtmp.size() > 0)
		{
			i = qtmp.remove_from_front();
			if (!nodes[i].split_flag) _T[s]->qD->add(i);
		}
		if (i_eliminate != NODE_NULL) nodes[i_eliminate].split_flag = i_eliminate_flag;
		qtmp.destruct();
	}

	int tmp_vector_size = 0;
	C->oc_list_num = 0;
	ordering.InitSplit(current_component->oc_list_first);
	while (q.size() > 0)
	{
		i = q.remove_from_front();
		nodes[i].split_flag = 0;
		if (nodes[i].component_prev == NODE_NULL) node_first = current_component->first = nodes[i].component_next;
		else nodes[nodes[i].component_prev].component_next = nodes[i].component_next;
		if (nodes[i].component_next != NODE_NULL) nodes[nodes[i].component_next].component_prev = nodes[i].component_prev;
		nodes[i].component_prev = component_last;
		if (component_last == NODE_NULL) component_last = C->first = i;
		else nodes[component_last].component_next = i;
		component_last = i;

		remove_from_source_seeds(i);
		if (nodes[i].excess > 0) add_to_source_seeds(i, C);

		ordering.Move(i, [&](int j) { return nodes[j].split_flag; } );

		C->node_num ++;
		if      (nodes[i].label < 0) C->num0 ++;
		else if (nodes[i].label > 0) C->num1 ++;
	}
	node_num -= C->node_num;
	current_component->node_num = node_num;
	edge_num -= arc_num_x / 2 + arc_num_xy;
	C->edge_num = arc_num_x / 2;
	T0.num -= C->num0; T1.num -= C->num1;
	if (component_last != NODE_NULL) nodes[component_last].component_next = NODE_NULL;

	C->oc_list_num = ordering.FinishSplit(current_component->oc_list_first, C->oc_list_first);
	current_component->oc_list_num -= C->oc_list_num;

	Component* C0;
	Component* C1;
	if (s)
	{
		C0 = current_component;
		C1 = C;
		C->oc_seed_last = C0->oc_seed_last;
		C->oc_seed_num = C0->oc_seed_num;
	}
	else
	{
		C0 = C;
		C1 = current_component;
	}
	C0->oc_seed_last = NODE_NULL;
	C0->oc_seed_num = 0;

	current_component->edge_num = edge_num;

	//maxflow_num = 0;
	return C;
}

void OrderedCuts::set_seeds(int s)
{
	node_id i;
	if (s == 0)
	{
		for (i=current_component->source_seed_first; i != NODE_NULL; i=nodes[i].source_seed_next)
		{
			if (what_segment(i) == 0) mark_node(i);
		}
		//FOR_ALL_NODES(i)
		//{
		//	if (nodes[i].excess > 0 && !nodes[i].is_marked) { printf("wrong source_seeds! (i=%d)", i); exit(1); }
		//}
	}
	else
	{
		for (i=current_component->oc_list_first; ; i=ordering.GetNext(i))
		{
			assert(what_segment(i) == 1);
			mark_node(i);
			if (i == current_component->oc_seed_last) break;
		}
	}
}

inline void OrderedCuts::add_to_source_seeds(node_id i, Component* C)
{
	if (nodes[i].is_source_seed) return;
	node_id k = C->source_seed_first;
	C->source_seed_first = i;
	if (k != NODE_NULL) nodes[k].source_seed_prev = i;
	nodes[i].source_seed_next = k;
	nodes[i].source_seed_prev = NODE_NULL;
	nodes[i].is_source_seed = 1;
}

inline void OrderedCuts::remove_from_source_seeds(node_id i)
{
	if (!nodes[i].is_source_seed) return;
	if (nodes[i].source_seed_prev == NODE_NULL) current_component->source_seed_first = nodes[i].source_seed_next;
	else nodes[nodes[i].source_seed_prev].source_seed_next = nodes[i].source_seed_next;
	if (nodes[i].source_seed_next != NODE_NULL) nodes[nodes[i].source_seed_next].source_seed_prev = nodes[i].source_seed_prev;
	nodes[i].is_source_seed = 0;
}

void OrderedCuts::eliminate_node(node_id i)
{
	remove_from_source_seeds(i);

	arc_id a;

	node_num --;
	current_component->node_num = node_num;
	edge_num -= nodes[i].degree;
	current_component->edge_num = edge_num;
	if      (nodes[i].label < 0) T0.num --;
	else if (nodes[i].label > 0) T1.num --;

	FOR_ALL_ARCS(i, a)
	{
		node_id j = HEAD(i, a);
		arc_id arev = REV_ARC(i, a);

		add_tweights(j, GET_RCAP(i, a), 0);
		mark_node(j);
		remove_arc(i, a);
		remove_arc(j, arev);
		a --;

		add_to_source_seeds(j, current_component);
	}

	if (nodes[i].component_prev == NODE_NULL) node_first = current_component->first = nodes[i].component_next;
	else nodes[nodes[i].component_prev].component_next = nodes[i].component_next;
	if (nodes[i].component_next != NODE_NULL) nodes[nodes[i].component_next].component_prev = nodes[i].component_prev;

	//maxflow_num = 0;
}



void OrderedCuts::Solve(int s, int list_num, std::vector<int>& list, OCNode* OCnodes, GH_REAL INFTY)
{
	assert(list_num > 0);
	Graph::node_id i;

	ordering.Init(node_num, list_num, list);

	OCnodes[s].parent = s;
	OCnodes[s].cost = INFTY;

	maxflow();  // dummy call, no sources or sinks yet

	Component* Clast = get_current_component();
	Clast->prev = NULL;
	Clast->root = s;
	Clast->L = 1;
	Clast->source_seed_first = NODE_NULL;

	eliminate_node(s);

	Graph::node_id iprev = list[0];
	Clast->oc_list_first = iprev;
	Clast->oc_seed_last = NODE_NULL;
	Clast->oc_list_num = list_num;
	Clast->oc_seed_num = 0;

	while (Clast)
	{
		set_current_component(Clast);
		if (Clast->oc_list_num == 0)
		{
			node_id r = current_component->root;
			FOR_ALL_NODES(i)
			{
				OCnodes[i].parent = r;
				OCnodes[i].cost = OCnodes[r].cost;
			}
			Clast = Clast->prev;
			delete_current_component();
			continue;
		}


		int L = Clast->L;
		if (L > Clast->oc_list_num/2)  L = Clast->oc_list_num/2;
		if (L < 1) L = 1;

		while (Clast->oc_seed_num < L)
		{
			i = (Clast->oc_seed_last == NODE_NULL) ? Clast->oc_list_first : ordering.GetNext(Clast->oc_seed_last);
			add_tweights(i, 0, INFTY);
			mark_node(i);
			Clast->oc_seed_num ++;
			Clast->oc_seed_last = i;
		}
		while (Clast->oc_seed_num > L)
		{
			i = Clast->oc_seed_last;
			add_tweights(i, 0, -INFTY);
			mark_node(i);
			if (nodes[i].excess > 0) add_to_source_seeds(i, Clast);
			Clast->oc_seed_num --;
			Clast->oc_seed_last = ordering.GetPrev(i);
		}

		maxflow_total_num ++; maxflow_total_node_num += node_num; maxflow_total_edge_num += edge_num;
		double T = get_time();
		Graph::flowtype cost = maxflow();
		maxflow_time += get_time() - T;

		int segm = (get_segment_size(0) < get_segment_size(1)) ? 0 : 1;
		int i_eliminate = (L == 1) ? Clast->oc_list_first : NODE_NULL;
		Component* C = split_component(segm, i_eliminate);
		C->root = Clast->root;

		Component* C0;
		Component* C1;
		if (segm == 0) { C0 = C; C1 = Clast; }
		else           { C1 = C; C0 = Clast; }
		int n0 = ((MyComponent*)C0)->node_num, n1 = ((MyComponent*)C1)->node_num;
		// n0 = 0    =>    Lnew = 0.5*L
		// n1 = 0    =>    Lnew = 2*L
		double alpha = ((double)(n0 - n1)) / (n0 + n1);
		C0->L = C1->L = (int)(L*pow(2,alpha) + 0.5);

		if (L == 1)
		{
			if (segm != 0) set_current_component(C1);
			OCnodes[C1->oc_list_first].cost = cost;
			OCnodes[C1->oc_list_first].parent = C1->root;
			i = C1->root = C1->oc_list_first;

			C1->oc_list_num --;
			C1->oc_seed_num = 0;
			add_tweights(i, 0, -INFTY);
			eliminate_node(i);
			ordering.RemoveFirst(i, C1->oc_list_first);

			if (segm != 0) set_current_component(C0);
		}
		C->prev = Clast;
		Clast = C;

		if (((MyComponent*)Clast)->node_num > ((MyComponent*)Clast->prev)->node_num)
		{
			C = Clast->prev;
			Clast->prev = C->prev;
			C->prev = Clast;
			Clast = C;
		}
	}
}








