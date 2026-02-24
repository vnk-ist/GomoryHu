#ifndef __ORDRED_CUTS__
#define __ORDRED_CUTS__

#include "gomory_hu.h"
#include "ordering.h"
#include <vector>

#define IBFS_NAMESPACE OC
#define IBFS_BASE_H "BASE/base_oc.h"
#include "IBFS/ibfs.h"

struct OCNode
{
	int		parent;
	GH_REAL	cost;
};


class OrderedCuts : public OC::Graph
{
public:
	OrderedCuts(TmpGraph<GH_REAL>* input);
	~OrderedCuts();
	void Solve(int s, int list_num, std::vector<int>& list, OCNode* OCnodes, GH_REAL INFTY);

private:
	std::vector<node_id> tmp_vector;

	struct Component
	{
		Component* prev;
		node_id source_seed_first;
		node_id oc_list_first;
		node_id oc_seed_last;
		int oc_list_num;
		int oc_seed_num;
		int root;
		int L;
	};
	Component* get_current_component() { return current_component; }
	void set_current_component(Component* C);
	void delete_current_component();
	Component* split_component(int s, node_id i_eliminate);
	void set_seeds(int s);
	void eliminate_node(node_id i);

	void add_to_source_seeds(node_id i, Component* C);
	void remove_from_source_seeds(node_id i);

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

	Ordering<node_id> ordering;

	void remove_arc(node_id i, arc_id a);
	void mark_node_in_C(node_id i, MyComponent* C);

	// for debugging
	int node_num_orig;
};

#endif
