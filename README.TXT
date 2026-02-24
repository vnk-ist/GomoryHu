##################################################################################
#                                                                                #
#    GomoryHu - software for computing a Gomory-Hu tree of an undirected graph   #
#                               Version 2.0                                      #
#    http://http://pub.ist.ac.at/~vnk/software.html                              #
#                                                                                #
#    Vladimir Kolmogorov (vnk@ist.ac.at)                                         #
#    2024-2025                                                                   #
#                                                                                #
##################################################################################

1. Introduction.

This software library implements the Gomory-Hu algorithm described in

	"OrderedCuts: A new approach for computing Gomory-Hu tree"
	Vladimir Kolmogorov.
	arXiv technical report, August 2022.


The folder IBFS also includes a reimplementation of the IBFS algorithm from

	"Maximum flows by incremental breadth-first search"
	Andrew V. Goldberg, Sagi Hed, Haim Kaplan, Robert E. Tarjan, and Renato F. Werneck.
	In Algorithms - ESA, pages 457–468, 2011.

and its dynamic version from

	"Faster and more dynamic maximum flow by incremental breadth-first search"
	Andrew V. Goldberg, Sagi Hed, Haim Kaplan, Pushmeet Kohli, Robert E. Tarjan, and Renato F. Werneck.
	In Algorithms - ESA, pages 619–630, 2015.

(See IBFS/README.TXT for details).

If you use this software for research purposes, you should cite the relevant papers in any resulting publication.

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

This section shows how to use the library to compute a Gomory-Hu tree of the following graph:

		           5    
		   node0 ----- node1

///////////////////////////////////////////////////

#include <stdio.h>
#include "gomory_hu.h"

int main()
{
	int i, node_num = 2, edge_num_max = 1;
	GomoryHu* g = new GomoryHu(node_num, edge_num_max);

	g->AddEdge(0, 1,  /* capacity */ 5);

	g->options.method = GomoryHu::Options::METHOD_OC; // default method
	g->Solve();
	printf("Edges of GH tree:\n");
	for (i = 0; i < node_num; i++)
	{
		int j = g->GetParent(i);
		if (j >= 0)
		{
			printf("%d %d (cost=%d)\n", i, j, (int)g->GetCost(i));
		}
	}
	delete g;
	return 0;
}


