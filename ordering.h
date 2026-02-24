#ifndef __ORDERING__
#define __ORDERING__

#include <vector>
#include <functional>

template <typename NodeId> class Ordering
{
public:
#define INVALID_NODE_ID ((NodeId)-1)
	Ordering() { nodes = NULL; }
	~Ordering() { if (nodes) delete [] nodes; }

	void Init(int n, int num, auto list);
	void InitSplit(NodeId first);
	void Move(NodeId i, const std::function<bool(NodeId j)>& func);
	NodeId FinishSplit(NodeId& first_orig, NodeId& first_new);

	NodeId GetNext(NodeId i) { return nodes[i].next; }
	NodeId GetPrev(NodeId i) { return nodes[i].prev; }
	void RemoveFirst(NodeId i, NodeId& first) { nodes[i].rank = 0; NodeId j = nodes[i].next; if (j != INVALID_NODE_ID) nodes[j].prev = INVALID_NODE_ID; first = j; }
	void Remove(NodeId i, NodeId& first) { nodes[i].rank = 0; NodeId j = nodes[i].next, k = nodes[i].prev; if (j != INVALID_NODE_ID) nodes[j].prev = k; if (k != INVALID_NODE_ID) nodes[k].next = j; else first = j; }

private:
	struct Node
	{
		NodeId prev, next;
		int rank;
	};
	Node* nodes;
	NodeId first_orig;
	std::vector<NodeId> tmp_vector;
	int tmp_vector_size;
	int num_moved;
};

template <typename NodeId> inline void Ordering<NodeId>::Init(int n, int num, auto list)
{
	nodes = new Node[n];
	memset(nodes, 0, n*sizeof(Node));

	NodeId iprev = list[0], i;
	int k;
	nodes[iprev].prev = INVALID_NODE_ID;
	nodes[iprev].rank = 1;
	for (k=1; k<num; k++)
	{
		i = list[k];
		nodes[iprev].next = i;
		nodes[i].prev = iprev;
		nodes[i].rank = k+1;
		iprev = i;
	}
	nodes[iprev].next = INVALID_NODE_ID;
}

template <typename NodeId> inline void Ordering<NodeId>::InitSplit(NodeId first)
{
	first_orig = first;
	tmp_vector_size = 0;
	num_moved = 0;
}

template <typename NodeId> inline void Ordering<NodeId>::Move(NodeId i, const std::function<bool(NodeId j)>& func)
{
	if (nodes[i].rank <= 0) return;

	num_moved ++;
	nodes[i].rank *= -1;
	NodeId a, b, c, d;
	for (b=i,a=nodes[i].prev; a!=INVALID_NODE_ID; b=a,a=nodes[a].prev)
	{
		if (!func(a)) break;
		num_moved ++;
		nodes[a].rank *= -1;
	}
	for (c=i,d=nodes[i].next; d!=INVALID_NODE_ID; c=d,d=nodes[d].next)
	{
		if (!func(d)) break;
		num_moved ++;
		nodes[d].rank *= -1;
	}
	if (tmp_vector_size >= tmp_vector.size()) tmp_vector.resize(tmp_vector_size+1);
	tmp_vector[tmp_vector_size ++] = b;
	nodes[c].next = INVALID_NODE_ID;
	if (a != INVALID_NODE_ID) nodes[a].next = d;
	else first_orig = d;
	if (d != INVALID_NODE_ID) nodes[d].prev = a;
}

template <typename NodeId> inline NodeId Ordering<NodeId>::FinishSplit(NodeId& _first_orig, NodeId& _first_new)
{
	NodeId i;
	int k;

	_first_orig = first_orig;
	if (tmp_vector_size == 0)
	{
		_first_new = -1;
		return 0;
	}

	sort( tmp_vector.begin(),tmp_vector.begin()+tmp_vector_size, [&](NodeId i, NodeId j)
		{return (nodes[i].rank > nodes[j].rank);}
	);

	NodeId first_new = tmp_vector[0];
	i = INVALID_NODE_ID;
	for (k=0; k<tmp_vector_size; k++)
	{
		nodes[tmp_vector[k]].prev = i;
		for (i=tmp_vector[k]; ; i=nodes[i].next)
		{
			nodes[i].rank *= -1;
			if (nodes[i].next == INVALID_NODE_ID)
			{
				if (k < tmp_vector_size-1) nodes[i].next = tmp_vector[k+1];
				break;
			}
		}
	}
	_first_new = first_new;
	return num_moved;
}








#endif
