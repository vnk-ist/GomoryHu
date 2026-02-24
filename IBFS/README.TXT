This folder includes a reimplementation of the IBFS algorithm from

	"Maximum flows by incremental breadth-first search"
	Andrew V. Goldberg, Sagi Hed, Haim Kaplan, Robert E. Tarjan, and Renato F. Werneck.
	In Algorithms - ESA, pages 457–468, 2011.

and its dynamic version from

	"Faster and more dynamic maximum flow by incremental breadth-first search"
	Andrew V. Goldberg, Sagi Hed, Haim Kaplan, Pushmeet Kohli, Robert E. Tarjan, and Renato F. Werneck.
	In Algorithms - ESA, pages 619–630, 2015.

##################################################################

2. License & disclaimer.

    Copyright 2024-2025 Vladimir Kolmogorov (vnk@ist.ac.at).

    This software is under the GPL license.
    If you require another license, you may consider using version 2.21
    (which implements exactly the same algorithm, but does not have the option of reusing search trees).

    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
    "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
    LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
    A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
    OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
    SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
    LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
    DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
    THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
    (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
    OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

##################################################################

3. Example usage.

This section shows how to use the library to compute
a minimum cut on the following graph:

		        SOURCE
		       /       \
		     1/         \2
		     /      3    \
		   node0 -----> node1
		     |   <-----   |
		     |      4     |
		     \            /
		     5\          /6
		       \        /
		          SINK

///////////////////////////////////////////////////

#include <stdio.h>
#include "ibfs.h"

int main()
{
	Graph* g = new Graph(/*# of nodes*/ 2, /*maximum # of edges*/ 1);

	g->add_tweights(0,   /* capacities */  1, 5);
	g->add_tweights(1,   /* capacities */  2, 6);
	g->add_edge(0, 1,    /* capacities */  3, 4);

	int flow = g->maxflow();

	printf("Flow = %d\n", flow);
	printf("Minimum cut:\n");
	if (g->what_segment(0) == 0)
		printf("node0 is in the SOURCE set\n");
	else
		printf("node0 is in the SINK set\n");
	if (g->what_segment(1) == 1)
		printf("node1 is in the SOURCE set\n");
	else
		printf("node1 is in the SINK set\n");

	delete g;
	return 0;
}


///////////////////////////////////////////////////

If the graph is undirected (i.e. all for each edge (i,j) arcs i->j and j->i have the same cost) then there is an alternative (slightly more memory-efficient) way to call it.

#include <stdio.h>
#include "ibfs.h"

int main()
{
	TmpGraph<Graph::captype>* t = new TmpGraph<Graph::captype>(/*# of nodes*/ 2, /*maximum # of edges*/ 1);

	t->AddEdge(0, 1,  /* capacity */ 3);

	Graph* g = new Graph(t); // this will call "delete t", so don't call "delete t" again!!!

	g->add_tweights(0,   /* capacities */  1, 5);
	g->add_tweights(1,   /* capacities */  2, 6);

	int flow = g->maxflow();

	printf("Flow = %d\n", flow);
	printf("Minimum cut:\n");
	if (g->what_segment(0) == 0)
		printf("node0 is in the SOURCE set\n");
	else
		printf("node0 is in the SINK set\n");
	if (g->what_segment(1) == 1)
		printf("node1 is in the SOURCE set\n");
	else
		printf("node1 is in the SINK set\n");

	delete g;
	return 0;
}
