#include "ibfs.h"

#ifdef IBFS_NAMESPACE
using namespace IBFS_NAMESPACE;
#endif

#ifdef IBFS_QUEUE_FLAG
	#define QUEUE_FLAG(x) x
#else
	#define QUEUE_FLAG(x)
#endif

/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////




#define HAS_TREE_PARENT(i) (nodes[i].parent != PARENT_NULL && IS_CHILD(HEAD(i, nodes[i].parent), REV_ARC(i, nodes[i].parent)))

#define IS_IN_NONSATURATED(i, a)   ( s ? IS_REV_NONSATURATED(i, a) : IS_NONSATURATED(i, a) )
#define IS_OUT_NONSATURATED(i, a)  ( s ? IS_NONSATURATED(i, a) : IS_REV_NONSATURATED(i, a) )



#define IBFS_BASE_IBFS_CPP_SECTION
#include IBFS_BASE_H
#undef IBFS_BASE_IBFS_CPP_SECTION


/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////

#ifdef IBFS_SPECIAL_ORPHANS_LIST
inline void Graph::OrphanNodeList::reset()
{
	t_first = NODE_NULL;
}
inline void Graph::OrphanNodeList::add(node_id i, node* nodes)
{
	nodes[i].bucket_next = t_first;
	t_first = i;
}
inline Graph::node_id Graph::OrphanNodeList::remove(node* nodes)
{
	node_id i = t_first;
	t_first = nodes[i].bucket_next;
	return i;
}
inline bool Graph::OrphanNodeList::is_empty() { return (t_first == NODE_NULL); }
#endif

/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////////////////////////////////////////////////////////////


Graph::SearchTree::SearchTree(Graph* _G, int s, BucketsOrphans& _buckets_orphans, BucketsMarked& _buckets_marked, BucketsHoles& _buckets_holes, NodeListBuf& _buckets_buf) 
	: G(_G), 
	  buckets_marked(_buckets_marked), buckets_orphans(_buckets_orphans), buckets_holes(_buckets_holes), buckets_buf(_buckets_buf)
{
}







void Graph::mark_node(node_id i)
{
	if (nodes[i].is_marked) return;
	nodes[i].is_marked = 1;
	q_special.add(i);
}

void Graph::update_edge(node_id i, arc_id a, captype delta_cap, captype delta_rev_cap)
{
	node_id j = HEAD(i, a);
	arc_id a_rev = REV_ARC(i, a);
	GET_RCAP(i, a) += delta_cap;
	GET_RCAP(j, a_rev) += delta_rev_cap;
	int push = 0, di = nodes[i].label, dj = nodes[j].label;

	if (di < dj)
	{
		push = (di > 0 || dj < 0) ? 1 : -1;
	}
	else if (di > dj)
	{
		push = (dj > 0 || di < 0) ? -1 : 1;
	}
	else
	{
		if (GET_RCAP(i, a) < 0) push = 1;
		else if (GET_RCAP(j, a_rev) < 0) push = -1;
	}

	if (push < 0) { node_id itmp = i; i = j; j = itmp; arc_id atmp = a; a = a_rev; a_rev = atmp; }

	if (push)
	{
		captype delta = GET_RCAP(i, a);
		GET_RCAP(i, a) = 0;
		GET_RCAP(j, a_rev) += delta; if (GET_RCAP(j, a_rev) < 0) { GET_RCAP(j, a_rev) = 0; printf("Negative weights!\n"); }

		if (delta < 0)
		{
			if (nodes[i].excess < 0) flow += (-nodes[i].excess < -delta) ? -nodes[i].excess : -delta;
			if (nodes[j].excess > 0) flow += (nodes[j].excess < -delta) ? nodes[j].excess : -delta;
			flow += delta;
		}
		else
		{
			if (nodes[i].excess > 0) flow += (nodes[i].excess < delta) ? nodes[i].excess : delta;
			if (nodes[j].excess < 0) flow += (-nodes[j].excess < delta) ? -nodes[j].excess : delta;
			flow -= delta;
		}
		nodes[i].excess -= delta;
		nodes[j].excess += delta;
	}

	PUSH_FLOW(i, a, 0);
	PUSH_FLOW(j, a_rev, 0);
	nodes[i].parent_flag = 0;
	nodes[j].parent_flag = 0;

	if (IS_CHILD(j, a_rev))
	{
		int s = (di > 0) ? 1 : 0;
		if (!IS_OUT_NONSATURATED(j, a_rev))
		{
			REMOVE_CHILD(j, a_rev);
			nodes[i].parent = PARENT_NULL;
		}
	}
	else if (IS_CHILD(i, a))
	{
		int s = (di > 0) ? 1 : 0;
		if (!IS_OUT_NONSATURATED(i, a))
		{
			REMOVE_CHILD(i, a);
			nodes[j].parent = PARENT_NULL;
		}
	}
}


void Graph::reset_trees()
{
	if (options.verbose >= 2 && maxflow_num) printf("*");
	Q0.reset();
	Q1.reset();
	Q2.reset();
	q_special.reset();
	alloc_level(1);
	maxflow_num = 0;

	int s;
	for (s=0; s<2; s++)
	{
		_T[s]->D = _T[s]->DD = 1;
		_T[s]->qD = _T[s]->qDD = s ? (&Q1) : (&Q0);
		_T[s]->n_work = 0;
	}
}

template <int BASE> void Graph::maxflow_init()
{
	node_id i;

	T0.num = T1.num = 0;

	FOR_ALL_NODES(i)
	{
		nodes[i].is_marked = 0;
		nodes[i].parent_flag = 0;
		nodes[i].timestamp = 0;
		nodes[i].parent = PARENT_NULL;
		RESET_CHILDREN(i);

		if (nodes[i].excess == 0) nodes[i].label = 0;
		else
		{
			if (nodes[i].excess > 0)
			{
				nodes[i].label = 1;
				T1.qD->add(i);
				T1.num ++;
			}
			else
			{
				nodes[i].label = -1;
				T0.qD->add(i);
				T0.num ++;
			}
			QUEUE_FLAG(nodes[i].queue_flag = 1);
		}
	}
}

template <int BASE> void Graph::maxflow_incremental_init()
{
	if (options.check_optimality)
	{
		test_consistency();
	}
	node_id i;

	MyQueue<node_id>* q_tmp;
	if      (&Q0 != T0.qDD && &Q0 != T1.qDD) q_tmp = &Q0;
	else if (&Q1 != T0.qDD && &Q1 != T1.qDD) q_tmp = &Q1;
	else if (&Q2 != T0.qDD && &Q2 != T1.qDD) q_tmp = &Q2;
	else exit(1);

	T0.flow_local = T1.flow_local = 0;

	while (q_special.size() > 0)
	{
		i = q_special.remove_from_front();
		assert(nodes[i].is_marked);
		nodes[i].is_marked = 0;
		if (nodes[i].label == 0)
		{
			if (nodes[i].excess == 0) continue;
			nodes[i].parent = PARENT_NULL;
			nodes[i].parent_flag = 0;
			RESET_CHILDREN(i);
			if (nodes[i].excess > 0)
			{
				nodes[i].label = T1.DD; T1.num ++;
				T1.qDD->add(i);
			}
			else
			{
				nodes[i].label = -T0.DD; T0.num ++;
				T0.qDD->add(i);
			}
			QUEUE_FLAG(nodes[i].queue_flag = 1);
		}
		else if (nodes[i].label < 0)
		{
			int s = 0, sign = -1, d = -nodes[i].label;
			if (nodes[i].excess > 0)
			{
				buckets_holes[d].add(i, buckets_holes_buf); buckets_holes.touch(d);
			}
			if (nodes[i].excess >= 0)
			{
				if (!HAS_TREE_PARENT(i))
				{
					buckets_orphans[d].add(i, buckets_orphans_buf); buckets_orphans.touch(d);
				}
			}
			else if (HAS_TREE_PARENT(i))
			{
				REMOVE_CHILD(HEAD(i, nodes[i].parent), REV_ARC(i, nodes[i].parent));
				if (nodes[i].parent_flag && nodes[i].parent != FIRST_ARC(i)) nodes[i].parent --;
				else { nodes[i].parent = PARENT_NULL; nodes[i].parent_flag = 0; }
			}
		}
		else
		{
			int s = 1, sign = 1;
			if (nodes[i].excess <= 0) q_tmp->add(i);
			else if (HAS_TREE_PARENT(i))
			{
				REMOVE_CHILD(HEAD(i, nodes[i].parent), REV_ARC(i, nodes[i].parent));
				if (nodes[i].parent_flag && nodes[i].parent != FIRST_ARC(i)) nodes[i].parent --;
				else { nodes[i].parent = PARENT_NULL; nodes[i].parent_flag = 0; }
			}
		}
	}
	T0.process_orphans<0, BASE>();
	while (q_tmp->size() > 0)
	{
		i = q_tmp->remove_from_front();
		int s = 1, sign = 1, d = nodes[i].label;
		if (nodes[i].excess < 0) { buckets_holes[d].add(i, buckets_holes_buf); buckets_holes.touch(d); }
		if (!HAS_TREE_PARENT(i)) { buckets_orphans[d].add(i, buckets_orphans_buf); buckets_orphans.touch(d); }
	}
	q_tmp->reset();
	T1.process_orphans<1, BASE>();

	flow += T0.flow_local + T1.flow_local;
}


template <int s> inline void Graph::SearchTree::remove_from_tree(node_id i)
{
	int sign = 2*s - 1;
	nodes[i].parent = PARENT_NULL;
	nodes[i].parent_flag = 0;
	if (sign*nodes[i].excess < 0)
	{
		nodes[i].label = -sign*G->_T[1-s]->DD;
		G->_T[1-s]->qDD->add(i);
		G->_T[1-s]->num ++;
		QUEUE_FLAG(nodes[i].queue_flag = 1);
	}
	else
	{
		nodes[i].label = 0;
	}
	num --;
}


template <int s, int BASE> inline void Graph::SearchTree::relabel_orphan(node_id i)
{
	int sign = 2*s - 1;
	int d = sign*nodes[i].label;
	arc_id a;

	if (nodes[i].parent_flag) { a = NEXT_ARC(nodes[i].parent); nodes[i].parent_flag = 0; }
	else a = FIRST_ARC(i);
	if (d != 1)
	{
		int L = sign*(d - 1);
		FOR_REMAINING_ARCS(i, a)
		{
			node_id j = HEAD(i, a);
			if ( IS_IN_NONSATURATED(i, a) && nodes[j].label == L )
 			{
				ADD_CHILD(j, REV_ARC(i, a));
				nodes[i].parent = a;
				nodes[i].parent_flag = 1;
				if (sign*nodes[i].excess < 0)
				{
					buckets_holes[sign*nodes[i].label].add(i, buckets_holes_buf); 
					buckets_holes.touch_max(sign*nodes[i].label);
				}
				return;
			}
		}
	}

	if (d == DD)
	{
		remove_from_tree<s>(i);
		return;
	}

	int dj_min = DD;
	FOR_ALL_ARCS(i, a)
	{
		node_id j = HEAD(i, a);
		if ( IS_IN_NONSATURATED(i, a) && dj_min > sign*nodes[j].label && sign*nodes[j].label > 0 )
		{
			dj_min = sign*nodes[j].label;
			nodes[i].parent = a;
			nodes[i].parent_flag = 1;
			if (dj_min == d) break;
		}
	}

	int arc_index;
	_FOR_TREE_CHILDREN(i, a, arc_index, 
	{
		node_id j = HEAD(i, a);
		if (sign*nodes[j].excess <= 0) buckets_orphans[sign*nodes[j].label].add(j, buckets_orphans_buf);
	} );
	RESET_CHILDREN(i);

	int di_new = dj_min + 1;
	assert(di_new > d);

	if (dj_min == DD)
	{
		remove_from_tree<s>(i);
		return;
	}

	nodes[i].label = sign*di_new;
	node_id j = HEAD(i, nodes[i].parent);
	ADD_CHILD(j, REV_ARC(i, nodes[i].parent));
	if (sign*nodes[i].excess < 0)
	{
		buckets_holes[sign*nodes[i].label].add(i, buckets_holes_buf); buckets_holes.touch_max(sign*nodes[i].label);
	}
	if (sign*nodes[i].label == DD)
	{
		qDD->add(i);
		QUEUE_FLAG(nodes[i].queue_flag = 1);
	}
}

template <int s, int BASE> void Graph::SearchTree::discharge_hole(node_id i)
{
	int sign = 2*s-1;

	while ( 1 )
	{
		assert(sign*nodes[i].excess < 0);
		arc_id a = nodes[i].parent;
		node_id j = HEAD(i, a);
		assert ( IS_IN_NONSATURATED(i, a) && sign*nodes[j].label > 0 && sign*nodes[j].label < sign*nodes[i].label );
		captype delta = s ? GET_RCAP(j, REV_ARC(i, a)) : GET_RCAP(i, a);
		if (delta > -sign*nodes[i].excess) delta = -sign*nodes[i].excess;

		PUSH_FLOW(i, a, -sign*delta);
		nodes[i].excess += sign*delta;
		if ( !IS_IN_NONSATURATED(i, a) )
		{
			node_id j = HEAD(i, a);
			REMOVE_CHILD(j, REV_ARC(i, a));
			buckets_orphans[sign*nodes[i].label].add(i, buckets_orphans_buf);
			buckets_orphans.touch(sign*nodes[i].label);
			buckets_holes.touch(sign*nodes[i].label);
		}
		else
		{
			assert(nodes[i].excess == 0);
		}

		///////

		i = HEAD(i, a);
		if (sign*nodes[i].excess <= 0)
		{
			nodes[i].excess -= sign*delta;
			continue;
		}
		tcaptype i_excess_old = nodes[i].excess;
		nodes[i].excess -= sign*delta;
		if (sign*nodes[i].excess > 0)
		{
			flow_local += delta;
			break;
		}
		flow_local += sign*i_excess_old;
		//assert(!HAS_TREE_PARENT(i));
		if (HAS_TREE_PARENT(i)) { if (nodes[i].excess == 0) break; } else
		{
			buckets_orphans[sign*nodes[i].label].add(i, buckets_orphans_buf);
			buckets_orphans.touch(sign*nodes[i].label);
			buckets_holes.touch(sign*nodes[i].label);
			break;
		}
	}
}



///////////////////////////////////////////////////////////////////////////////////



template <int s, int BASE> void Graph::SearchTree::grow_level()
{
	int sign = 2*s - 1;
	node_id i;
	arc_id a;

	DD ++;
	G->alloc_level((G->T0.DD > G->T1.DD ? G->T0.DD : G->T1.DD) + 1);
	if      (&G->Q0 != qD && &G->Q0 != G->_T[1-s]->qD) qDD = &G->Q0;
	else if (&G->Q1 != qD && &G->Q1 != G->_T[1-s]->qD) qDD = &G->Q1;
	else if (&G->Q2 != qD && &G->Q2 != G->_T[1-s]->qD) qDD = &G->Q2;
	else assert(0);
	qDD->reset();

	while ( qD->size() > 0 )
	{
		i = qD->remove_from_front();
		if (nodes[i].label != sign*D) continue;
#ifdef IBFS_QUEUE_FLAG
		if (nodes[i].queue_flag == 0) continue;
		nodes[i].queue_flag = 0;
#endif
		unsigned int arc_index;
		_FOR_ALL_ARCS(i, a, arc_index)
		{
			while ( IS_OUT_NONSATURATED(i, a) )
			{
				node_id j = HEAD(i, a);
				if (sign*nodes[j].label > 0)
				{
					break;
				}
				else if (nodes[j].label == 0)
				{
					nodes[j].label = sign*DD;
					nodes[j].parent = REV_ARC(i, a);
					_ADD_CHILD(i, arc_index);
					nodes[j].parent_flag = 0;
					RESET_CHILDREN(j);
					qDD->add(j);
					num ++;
					QUEUE_FLAG(nodes[j].queue_flag = 1);
					break;
				}
				G->n_aug ++;
				if (s) G->augment<BASE>(i, a, j);
				else   G->augment<BASE>(j, REV_ARC(i, a), i);
				if (nodes[i].label != sign*D) { i = NODE_NULL; break; }
			}

			if (i == NODE_NULL) break;
		}
	}

	D = DD;
	qD->reset();
	qD = qDD;
}



template <int s> Graph::captype Graph::SearchTree::augment_find_path_delta(node_id i, captype delta, node_id* ilast)
{
	int sign = 2*s - 1;

	while (nodes[i].excess == 0)
	{
		arc_id a;
		a = nodes[i].parent;
		captype c = s ? GET_RCAP(HEAD(i, a), REV_ARC(i, a)) : GET_RCAP(i, a);
		if (delta > c) delta = c;
		i = HEAD(i, a);
	}
	if (delta > sign*nodes[i].excess) delta = sign*nodes[i].excess;
	if (ilast) *ilast = i;
	return delta;
}


// For node i define Fi = max{ i->excess, 0 }. 
// After updating i->excess we need to update flow_local += Fi_old - Fi_new

template <int s, int BASE> void Graph::SearchTree::augment_path_naive(node_id i, captype delta)
{
	int sign = 2*s - 1;

	while (nodes[i].excess == 0)
	{
		arc_id a = nodes[i].parent;
		PUSH_FLOW(i, nodes[i].parent, -sign*delta);
		if ( !IS_IN_NONSATURATED(i, a) )
		{
			node_id j = HEAD(i, a);
			REMOVE_CHILD(j, REV_ARC(i, nodes[i].parent));
			if (sign*nodes[i].excess <= 0)
			{
				buckets_orphans[sign*nodes[i].label].add(i, buckets_orphans_buf);
				buckets_orphans.touch(sign*nodes[i].label);
			}
		}
		i = HEAD(i, a);
	}
	nodes[i].excess -= sign*delta;
	if (s) flow_local += delta;
	if (sign*nodes[i].excess <= 0)
	{
		if (!HAS_TREE_PARENT(i))
		{
			buckets_orphans[sign*nodes[i].label].add(i, buckets_orphans_buf);
			buckets_orphans.touch(sign*nodes[i].label);
		}
	}

	process_orphans<s,BASE>();
}


template <int s, int BASE> void Graph::SearchTree::augment_path(node_id i, captype delta)
{
	int sign = 2*s - 1;

	if (s == 0) flow_local -= delta;
	if (nodes[i].excess == 0)
	{
		nodes[i].excess = -sign*delta;
		discharge_hole<s,BASE>(i);
	}
	else
	{
		assert(delta > sign*nodes[i].excess);
		if (sign*nodes[i].excess > 0) flow_local += sign*nodes[i].excess;
		nodes[i].excess -= sign*delta;
		buckets_orphans[sign*nodes[i].label].add(i, buckets_orphans_buf);
		buckets_orphans.touch(sign*nodes[i].label);
		buckets_holes.touch(sign*nodes[i].label);
	}
	process_orphans<s,BASE>();
}




template <int s, int BASE> void Graph::SearchTree::process_orphans()
{
	int sign = 2*s - 1;
	node_id i;

	G->timestamp ++;

	int n_unique_relabel = 0, n_nonunique_relabel = 0;
	bool three_pass_stage = 0;
	while ( 1 )
	{
		int d = buckets_orphans.min_level();
		int d_holes = buckets_holes._max_level(); if (d_holes <= 0) d_holes = INT_MAX;
		if (d_holes < d)
		{
			while ( 1 )
			{
				if ( buckets_holes.is_empty(d_holes) ) { buckets_holes.dec_max_level(); break; }
				i = buckets_holes[d_holes].remove(buckets_holes_buf);
				if (nodes[i].label != sign*d_holes || sign*nodes[i].excess >= 0 || !HAS_TREE_PARENT(i)) continue;
				discharge_hole<s,BASE>(i);
				G->timestamp ++;
				n_unique_relabel = n_nonunique_relabel = 0;
				break;
			}
			continue;
		}
		if (d < INT_MAX)
		{
			while ( !buckets_orphans.is_empty(d) )
			{
				i = buckets_orphans[d].remove(buckets_orphans_buf);
				assert (nodes[i].label == sign*d && !HAS_TREE_PARENT(i) && sign*nodes[i].excess <= 0);

				relabel_orphan<s,BASE>(i);

				if (nodes[i].timestamp != G->timestamp)
				{
					n_unique_relabel ++;
					n_work ++;
					nodes[i].timestamp = G->timestamp;
				}
				else
				{
					n_nonunique_relabel ++;
					if (G->options.three_pass_threshold >= 0 && n_nonunique_relabel > G->options.three_pass_threshold*n_unique_relabel)
					//if ((rand() % 20) == 0)
					{
						three_pass_stage = true;
						break;
					}
				}
			}
			buckets_orphans.touch(d + 1);
			if (three_pass_stage)
			{
				process_orphans_three_passes<s,BASE>();
				three_pass_stage = false;
				G->timestamp ++;
				n_unique_relabel = n_nonunique_relabel = 0;
			}
			continue;
		}
		break;
	}
	buckets_holes.max_level();
}

template <int s, int BASE> void Graph::SearchTree::process_orphans_three_passes()
{
	int sign = 2*s - 1;

	int d;
	node_id i;
	arc_id a;

	// first pass: determine which nodes should be relabeled, add them to G->q_threepass
	int d_marked_min = buckets_orphans.min_level();
	while ((d = buckets_orphans.min_level()) < INT_MAX)
	{
		int L = sign*(d - 1);
		while ( !buckets_orphans.is_empty(d) )
		{
			i = buckets_orphans[d].remove(buckets_orphans_buf);
			assert (nodes[i].label == sign*d && !HAS_TREE_PARENT(i) && sign*nodes[i].excess <= 0);

			if (nodes[i].parent_flag) { a = NEXT_ARC(nodes[i].parent); nodes[i].parent_flag = 0; }
			else a = FIRST_ARC(i);
			nodes[i].parent = PARENT_NULL;
			if (d > 1)
			{
				FOR_REMAINING_ARCS(i, a)
				{
					node_id j = HEAD(i, a);
					if ( IS_IN_NONSATURATED(i, a) && nodes[j].label == L )
					{
						ADD_CHILD(j, REV_ARC(i, a));
						nodes[i].parent = a;
						nodes[i].parent_flag = 1;
						if (sign*nodes[i].excess < 0)
						{
							buckets_holes[sign*nodes[i].label].add(i, buckets_holes_buf); 
							buckets_holes.touch_max(sign*nodes[i].label);
						}
						break;
					}
				}
			}
			if (nodes[i].parent == PARENT_NULL)
			{
				int arc_index;
				_FOR_TREE_CHILDREN(i, a, arc_index, 
				{
					node_id j = HEAD(i, a);
					if (sign*nodes[j].excess <= 0) buckets_orphans[sign*nodes[j].label].add(j, buckets_orphans_buf);
				} );
				RESET_CHILDREN(i);
	
				nodes[i].label = 0;
				G->q_threepass.add(i);
				nodes[i].is_marked = 1;
			}
		}
		buckets_orphans.touch(d + 1);
	}

	// second pass
	while (G->q_threepass.size() > 0)
	{
		i = G->q_threepass.remove_from_front();
		assert(nodes[i].is_marked);
		nodes[i].is_marked = 0;
		nodes[i].parent_flag = 0;

		int dj_min = DD;
		FOR_ALL_ARCS(i, a)
		{
			node_id j = HEAD(i, a);
			if ( IS_IN_NONSATURATED(i, a) && dj_min > sign*nodes[j].label && sign*nodes[j].label > 0 )
			{
				dj_min = sign*nodes[j].label;
				nodes[i].parent = a;
			}
		}
		if (dj_min < DD)
		{
			d = dj_min + 1;
			nodes[i].label = sign*d;
			buckets_marked[d].add(i, buckets_marked_buf);
		}
		else
		{
			num --;
			if (sign*nodes[i].excess < 0)
			{
				G->q_special.add(i);
			}
		}
	}

	// third pass
	for (d=d_marked_min; d<=DD; d++)
	{
		int d_plus = d+1;
		while ( !buckets_marked.is_empty(d) )
		{
			i = buckets_marked[d].remove(buckets_marked_buf);
			if (nodes[i].label != sign*d) continue;

			a = nodes[i].parent;
			node_id j = HEAD(i, a);
			ADD_CHILD(j, REV_ARC(i, a));
			if (sign*nodes[i].excess < 0)
			{
				buckets_holes[d].add(i, buckets_holes_buf); 
				buckets_holes.touch_max(d);
			}

			if (d == DD)
			{
				qDD->add(i);
				QUEUE_FLAG(nodes[i].queue_flag = 1);
			}
			else
			{
				FOR_ALL_ARCS(i, a)
				{
					node_id j = HEAD(i, a);
					if ( ! IS_OUT_NONSATURATED(i, a) ) continue;
					if (nodes[j].label == 0) num ++;
					else if (sign*nodes[j].label <= d_plus) continue;
					nodes[j].label = sign*d_plus;
					nodes[j].parent = REV_ARC(i, a);
					buckets_marked[d_plus].add(j, buckets_marked_buf);
				}
			}
		}
	}

	while (G->q_special.size() > 0)
	{
		i = G->q_special.remove_from_front();
		if (nodes[i].label != 0) continue;
		num ++;
		remove_from_tree<s>(i);
	}
}

template <int BASE> void Graph::augment(node_id i1, arc_id abridge, node_id i0)
{
	captype delta = GET_RCAP(i1, abridge);
	captype delta_bridge = delta;
	T0.i_augment = i0;
	T1.i_augment = i1;
	T0.flow_local = T1.flow_local = 0;

	if (G->options.augment_strategy == 0)
	{
		delta = T0.augment_find_path_delta<0>(i0, delta);
		delta = T1.augment_find_path_delta<1>(i1, delta);
		T0.augment_path_naive<0, BASE>(i0, delta);
		T1.augment_path_naive<1, BASE>(i1, delta);
	}
	else
	{
		node_id i0last;
		node_id i1last;
		captype delta0 = T0.augment_find_path_delta<0>(i0, delta, &i0last);
		captype delta1 = T1.augment_find_path_delta<1>(i1, delta, &i1last);
		if (G->options.augment_strategy == 1)
		{
			if (nodes[i0last].label != -1 || nodes[i1last].label != 1) { delta = (delta0 < delta1) ? delta0 : delta1; }
		}
		else
		{
			if (nodes[i0last].label != -1 || nodes[i1last].label != 1)	{ delta = (delta0 < delta1) ? delta0 : delta1; }
			else if (delta0 > delta1)									{ if (nodes[i0last].label == -1) delta = delta0; }
			else														{ if (nodes[i1last].label ==  1) delta = delta1; }
		}

		if (delta1 >= delta) T1.augment_path_naive<1, BASE>(i1, delta);
		else                 T1.augment_path<1, BASE>(i1, delta);

		if (delta0 >= delta) T0.augment_path_naive<0, BASE>(i0, delta);
		else                 T0.augment_path<0, BASE>(i0, delta);
	}

	PUSH_FLOW(i1, abridge, delta);
	flow += T0.flow_local + T1.flow_local;
}




Graph::flowtype Graph::maxflow()
{
	init_graph();
	if (BASE == 0) return maxflow<0>();
	if (BASE == 1) return maxflow<1>();
	if (BASE == 2) return maxflow<2>();
	exit(1);
}

template <int BASE> Graph::flowtype Graph::maxflow()
{
	//PrintGraph();
	//PrintLabels();
	G = this;

	double t0 = get_time();

	Q0.init(&Q_buf);
	Q1.init(&Q_buf);
	Q2.init(&Q_buf);
	q_special.init(&Q_buf);
	q_threepass.init(&Q_buf);

	if (options.never_reuse) maxflow_num = 0;

	if (maxflow_num == 0 || T0.n_work + T1.n_work > options.reset_trees_freq*node_num) reset_trees();

	if (maxflow_num ++ == 0) maxflow_init<BASE>();
	else                     maxflow_incremental_init<BASE>();
	int s = (T0.qD->size() < T1.qD->size()) ? 1 : 0; // will be flipped
	n_aug = 0;


	while ( 1 )
	{
		//if (options.segm <= 1)
		//{
		//	if ( T0.qD->size() == 0 && T1.qD->size() == 0 ) { s_cannotgrow = options.segm; break; }
		//}
		//else
		{
			if ( T0.qD->size() == 0 && options.segm != 1 ) { s_cannotgrow = 0; break; }
			if ( T1.qD->size() == 0 && options.segm != 0 ) { s_cannotgrow = 1; break; }
		}

		if (n_aug == 0 || options.alternate_trees) s = 1-s;
		else s = (T0.n_work < T1.n_work) ? 0 : 1;
		n_aug = 0;

		if (s == 0) T0.grow_level<0,BASE>();
		else        T1.grow_level<1,BASE>();

		if (options.Lmax && (T0.D + T1.D >= options.Lmax)) break;
	}

	if (options.check_optimality)
	{
		test_flow_maximality();
	}

	return flow;
}



////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////////////////////

void Graph::test_flow_maximality()
{
	node_id i;
	arc_id a;

	int segment_num[2] = { 0, 0 };

	int _node_num = 0, _edge_num = 0;
	FOR_ALL_NODES(i)
	{
		_node_num ++;
		int s = what_segment(i);
		segment_num[s] ++;
		if (  (s == 0 && nodes[i].excess < 0)
		   || (s == 1 && nodes[i].excess > 0) )
		{
			printf("nonmaximal flow!\n"); exit(1);
		}

		FOR_ALL_ARCS(i, a)
		{
			_edge_num ++;
			if (GET_RCAP(i, a) < 0) { printf("negative residual capacity!\n"); exit(1); }
			node_id j = HEAD(i, a);
			if (s == 0 && what_segment(j) == 1)
			{
				if (GET_RCAP(i, a) != 0)
				{
					printf("nonmaximal flow!\n"); exit(1);
				}
			}
		}
	}
	_edge_num /= 2;
	if (node_num != _node_num || edge_num != _edge_num)
	{
		printf("incorrect node_num / edge_num\n");
		//exit(1);
	}
	if (segment_num[0] != get_segment_size(0) || segment_num[1] != get_segment_size(1))
	{
		printf("incorrect counts\n");
		//exit(1);
	}
}


void Graph::test_consistency()
{
	node_id i;
	arc_id a;

	// set qD and qDD flags
	node_id i_max = 0;
	FOR_ALL_NODES(i) { if (i_max < i) i_max = i; }
	int* qD = new int[2 * (i_max + 1)];
	int* qDD = qD + (i_max + 1);
	for (i = 0; i <= i_max; i++) { qD[i] = qDD[i] = -1; }
	FOR_ALL_NODES(i) { qD[i] = qDD[i] = 0; }
	MyQueue<node_id>::Iterator d0(*T0.qD);
	while (d0.size() > 0) { i = d0.get_from_front(); assert(i <= i_max && qD[i] >= 0); if (i <= i_max && nodes[i].label < 0) qD[i] = 1; }
	MyQueue<node_id>::Iterator d1(*T1.qD);
	while (d1.size() > 0) { i = d1.get_from_front(); assert(i <= i_max && qD[i] >= 0); if (i <= i_max && nodes[i].label > 0) qD[i] = 1; }
	MyQueue<node_id>::Iterator dd0(*T0.qDD);
	while (dd0.size() > 0) { i = dd0.get_from_front(); assert(i <= i_max && qD[i] >= 0); if (i <= i_max && nodes[i].label < 0) qDD[i] = 1; }
	MyQueue<node_id>::Iterator dd1(*T1.qDD);
	while (dd1.size() > 0) { i = dd1.get_from_front(); assert(i <= i_max && qD[i] >= 0); if (i <= i_max && nodes[i].label > 0) qDD[i] = 1; }

	// now go through all nodes
	FOR_ALL_NODES(i)
	{
		if (!nodes[i].is_marked)
		{
			if (nodes[i].excess < 0)
			{
				assert(nodes[i].label < 0);
				int sign = -1, s = 0;
				assert(!HAS_TREE_PARENT(i));
			}
			if (nodes[i].excess > 0)
			{
				assert(nodes[i].label > 0);
				int sign = 1, s = 1;
				assert(!HAS_TREE_PARENT(i));
			}
		}
		if (nodes[i].parent_flag)
		{
			int s = (nodes[i].label < 0) ? 0 : 1, sign = 2 * s - 1;
			assert(nodes[i].parent != PARENT_NULL && nodes[i].label != 0);
			FOR_ALL_ARCS(i, a)
			{
				if (a == nodes[i].parent) break;
				node_id j = HEAD(i, a);
				assert((sign * nodes[j].label != sign * nodes[i].label - 1) || !IS_IN_NONSATURATED(i, a));
			}
		}
		if (nodes[i].label == 0)
		{
			assert(nodes[i].excess == 0 || nodes[i].is_marked);
			assert(nodes[i].parent == PARENT_NULL);
			continue;
		}

		int s = (nodes[i].label < 0) ? 0 : 1, sign = 2 * s - 1;
		int D = _T[s]->D, DD = _T[s]->DD;
		int di = sign * nodes[i].label;

		assert(di <= DD);
		if (di == DD && di > D) assert(qDD[i]);
		FOR_ALL_ARCS(i, a)
		{
			node_id j = HEAD(i, a);
			int dj = sign * nodes[j].label;
			if (IS_OUT_NONSATURATED(i, a))
			{
				if (di < D) assert(dj > 0 && dj <= di + 1);
				if (di == D) assert(dj > 0 || qD[i]);
			}
			if (a == nodes[i].parent && IS_IN_NONSATURATED(i, a) && di == dj + 1 && dj > 0)
			{
				assert(IS_CHILD(j, REV_ARC(i, a)));
			}
			else
			{
				assert(!IS_CHILD(j, REV_ARC(i, a)));
			}
		}

	}

	delete[] qD;
}

void Graph::PrintGraph()
{
	node_id i;
	arc_id a;

	printf("Graph (%d nodes), flow=%d:\n", node_num, (int)flow);
	FOR_ALL_NODES(i)
	{
		printf("  node %d (excess=%d):", i, (int)(nodes[i].excess));
		FOR_ALL_ARCS(i, a)
		{
			node_id j = HEAD(i, a);
			printf(" %d (%d)", j, (int)GET_RCAP(i, a));
		}
		printf("\n");
	}
}


void Graph::PrintLabels()
{
	printf("******** timestamp = %d ******\n", timestamp);
	node_id i;
	arc_id a;
	int arc_index;
	int s, d, _d;

	for (s=1; s>=0; s--)
	{
		int sign = 2*s - 1;
		if (s) printf("  tree S, D=[%d %d]: \n", T1.D, T1.DD); else printf("  tree T, D=[%d %d]: \n", T0.D, T0.DD);;

		SearchTree& Ts = *_T[s];
		for (_d=1; _d<=Ts.DD; _d++)
		{
			d = (s) ? _d : Ts.DD+1-_d;
			printf("    label %d: ", d);
			FOR_ALL_NODES(i)
			{
				if (nodes[i].label != sign*d) continue;
				if (nodes[i].excess > 0) printf("+"); else if (nodes[i].excess < 0) printf("-");
				printf("%d", i);
				if (nodes[i].is_marked) printf("*");
				int children_num = 0;
				_FOR_TREE_CHILDREN(i, a, arc_index, { children_num ++; });
				if (children_num == 0) printf(" ");
				else
				{
					children_num = 0;
					printf("[");
					_FOR_TREE_CHILDREN(i, a, arc_index, 
					{
						if (children_num ++ > 0) printf(" ");
						node_id j = HEAD(i, a);
						printf("%d", j);
					} );
					printf("] ");
				}
			}
			printf("\n");
		}
		/*
		FOR_ALL_NODES(_i)
		{
			i = nodes + _i;
			if (i->which_tree != s) continue;
			printf("%d (label=%d) children:", (int)(i-nodes), nodes[i].label);
			unsigned int arc_index;
			arc_id a;
			_FOR_ALL_ARCS(i, a, arc_index)
			{
				if (_IS_CHILD(i, arc_index)) printf(" %d", (int)(HEAD(i, a) - nodes));
			}
			printf("\n");
		}
		*/
	}
}


