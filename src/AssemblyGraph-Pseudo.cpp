#include "AssemblyGraph.hpp"
#include "Superbubble.hpp"
#include <functional>
#include <limits>
#include <set>
#include "deduplicate.hpp"
#include "GTest.hpp"
#include "htmlLog.hpp"
#include "Options.hpp"
#include "performanceLog.hpp"
#include "Tangle.hpp"
#include "TangleMatrix.hpp"
#include "timestamp.hpp"
using namespace shasta2;



// This turns the AssemblyGraph into a "pseudo" Assembly graph
// containing Segments that are are as long as possible,
// but that generally contain haplotype switches and
// other assembly errors (so-called "pseudo-haplotypes").
// This should be called after the AssemblyGraph has
// already been made single-stranded.



void AssemblyGraph::makePseudo()
{
    AssemblyGraph& assemblyGraph = *this;
    ostream noOutput(0);
    performanceLog << timestamp << "AssemblyGraph::makePseudo begins." << endl;
    const bool debug = false;
    if(debug) {
        cout << "AssemblyGraph::makePseudo begins." << endl;
    }

    // opt20 variant psc: before phasing, replace every small superbubble that has internal vertices
    // (<= 1000 bases of internal sequence) by its best-supported source-to-target path, so the pseudo
    // path does not end at a tiny unresolved tangle. The Final assembly was already written.
    {
        const uint64_t opt20MaxInternalLength = 1000;
        const uint64_t opt20MaxPathCount = 64;
        vector<Superbubble> superbubbles;
        findSuperbubbles(superbubbles);
        removeContainedSuperbubbles(superbubbles);
        std::set<edge_descriptor> removedEdges;
        uint64_t collapsedCount = 0;
        for(const Superbubble& superbubble: superbubbles) {
            if(superbubble.isBubble()) {
                continue;
            }
            const vertex_descriptor vS = superbubble.sourceVertex;
            const vertex_descriptor vT = superbubble.targetVertex;
            if(vS == vT) {
                continue;
            }

            // Skip it if it shares an edge with one already collapsed (pointer comparison only).
            bool overlaps = false;
            for(const edge_descriptor e: superbubble.internalEdges) {
                if(removedEdges.contains(e)) {
                    overlaps = true;
                    break;
                }
            }
            if(overlaps) {
                continue;
            }

            // Size limit.
            uint64_t totalLength = 0;
            for(const edge_descriptor e: superbubble.internalEdges) {
                totalLength += assemblyGraph[e].length();
            }
            if(totalLength > opt20MaxInternalLength) {
                continue;
            }

            // Enumerate source-to-target paths that use only internal edges.
            const std::set<edge_descriptor> internal(superbubble.internalEdges.begin(), superbubble.internalEdges.end());
            vector< vector<edge_descriptor> > paths;
            vector<edge_descriptor> path;
            vector<vertex_descriptor> pathVertices = {vS};
            bool tooMany = false;
            std::function<void(vertex_descriptor)> dfs = [&](vertex_descriptor v) {
                if(tooMany) {
                    return;
                }
                if(v == vT) {
                    paths.push_back(path);
                    if(paths.size() > opt20MaxPathCount) {
                        tooMany = true;
                    }
                    return;
                }
                BGL_FORALL_OUTEDGES(v, e, assemblyGraph, AssemblyGraph) {
                    if(not internal.contains(e)) {
                        continue;
                    }
                    const vertex_descriptor vNext = target(e, assemblyGraph);
                    if(std::find(pathVertices.begin(), pathVertices.end(), vNext) != pathVertices.end()) {
                        continue;   // opt20 psc2: simple paths only
                    }
                    path.push_back(e);
                    pathVertices.push_back(vNext);
                    dfs(vNext);
                    pathVertices.pop_back();
                    path.pop_back();
                }
            };
            dfs(vS);
            if(tooMany or paths.empty()) {
                continue;
            }

            // Best path (opt20 psc2): most anchors (steps) first, then highest minimum average coverage.
            uint64_t best = 0;
            double bestMin = -1.;
            uint64_t bestSteps = 0;
            for(uint64_t i=0; i<paths.size(); i++) {
                double minCoverage = std::numeric_limits<double>::max();
                uint64_t steps = 0;
                for(const edge_descriptor e: paths[i]) {
                    minCoverage = min(minCoverage, assemblyGraph[e].averageCoverage());
                    steps += assemblyGraph[e].size();
                }
                if((steps > bestSteps) or ((steps == bestSteps) and (minCoverage > bestMin))) {
                    best = i;
                    bestMin = minCoverage;
                    bestSteps = steps;
                }
            }

            // Replace the internal edges by one edge carrying the steps (and sequence) of the best path.
            edge_descriptor eNew;
            tie(eNew, ignore) = add_edge(vS, vT, AssemblyGraphEdge(nextEdgeId++), assemblyGraph);
            AssemblyGraphEdge& newEdge = assemblyGraph[eNew];
            bool allAssembled = true;
            for(const edge_descriptor e: paths[best]) {
                const AssemblyGraphEdge& edge = assemblyGraph[e];
                allAssembled = allAssembled and edge.wasAssembled;
                for(const AssemblyGraphEdgeStep& step: edge) {
                    newEdge.push_back(step);
                }
            }
            newEdge.wasAssembled = allAssembled;
            for(const edge_descriptor e: superbubble.internalEdges) {
                removedEdges.insert(e);
                boost::remove_edge(e, assemblyGraph);
            }
            ++collapsedCount;
        }
        cout << "opt20 psc: collapsed " << collapsedCount << " small superbubbles before pseudo phasing." << endl;
        compress();
    }

    // Gather candidate Segments.
    vector<Segment> segmentsToBeProcessed;
    BGL_FORALL_EDGES(segment, assemblyGraph, AssemblyGraph) {
        const vertex_descriptor v0 = source(segment, assemblyGraph);
        if(out_degree(v0, assemblyGraph) != 1) {
            continue;
        }
        if(in_degree(v0, assemblyGraph) != 2) {
            continue;
        }
        const vertex_descriptor v1 = target(segment, assemblyGraph);
        if(in_degree(v1, assemblyGraph) != 1) {
            continue;
        }
        if(out_degree(v1, assemblyGraph) != 2) {
            continue;
        }
        segmentsToBeProcessed.push_back(segment);
    }
    if(debug) {
        cout << "Found " << segmentsToBeProcessed.size() << " segments to be processed." << endl;
    }


    // Process them one by one.
    for(const Segment segment: segmentsToBeProcessed) {
        if(debug) {
            cout << "Working on " << id(segment) << endl;
        }
        const vertex_descriptor v0 = source(segment, assemblyGraph);
        const vertex_descriptor v1 = target(segment, assemblyGraph);

        // Create a Tangle consisting of this edge.
        // If degenerate, skip it (this can happen if an exit is also an entrance).
        const vector<vertex_descriptor> tangleVertices = {v0, v1};
        const Tangle tangle(assemblyGraph, tangleVertices);
        if((tangle.entrances.size() != 2) or(tangle.exits.size() != 2)) {
            if(debug) {
                cout << "Skipping degenerate tangle." << endl;
            }
            continue;
        }

        // Compute the TangleMatrix and run the likelihood ratio test.
        const TangleMatrix tangleMatrix(assemblyGraph, tangle.entrances, tangle.exits, noOutput);
        const GTest gTest(tangleMatrix.tangleMatrix, assemblyGraph.options.detangleEpsilon, true, true);
        SHASTA2_ASSERT(gTest.success);
        SHASTA2_ASSERT(gTest.hypotheses.size() == 2);
        const auto& hypothesis0 = gTest.hypotheses[0];
        const auto& hypothesis1 = gTest.hypotheses[1];
        if(debug) {
            cout << "Hypothesis 0: " <<
                (hypothesis0.connectivityMatrix[0][0] ? "in-phase" : "out-of-phase") <<
                " G=" << hypothesis0.G << endl;
            cout << "Hypothesis 1: " <<
                (hypothesis1.connectivityMatrix[0][0] ? "in-phase" : "out-of-phase") <<
                " G=" << hypothesis1.G << endl;
        }

        // Decide if we connect the entrances to the exits in-phase or
        // out-of-phase.
        const bool inPhase = hypothesis0.connectivityMatrix[0][0];

        if(debug) {
            cout << (inPhase ? "In-phase" : "Out-of-phase") << endl;
        }

        // Now do the two connections.
        for(uint64_t i=0; i<2; i++) {
            const Segment entrance = tangle.entrances[i];
            const Segment exit = tangle.exits[inPhase ? i : (1-i)];
            if(debug) {
                cout << "Connecting " << id(entrance) << " with " << id(exit) << endl;
            }

            // Disconnect the entrance from its target vertex.
            const vertex_descriptor v0 = source(entrance, assemblyGraph);
            const vertex_descriptor v1Old = target(entrance, assemblyGraph);
            const AnchorId anchorId1 = assemblyGraph[v1Old].anchorId;
            const vertex_descriptor v1New = add_vertex(AssemblyGraphVertex(anchorId1, assemblyGraph.nextVertexId++), assemblyGraph);
            add_edge(v0, v1New, assemblyGraph[entrance], assemblyGraph);
            boost::remove_edge(entrance, assemblyGraph);

            // Disconnect the exit from its source vertex.
            const vertex_descriptor v2Old = source(exit, assemblyGraph);
            const vertex_descriptor v3 = target(exit, assemblyGraph);
            const AnchorId anchorId2 = assemblyGraph[v2Old].anchorId;
            const vertex_descriptor v2New = add_vertex(AssemblyGraphVertex(anchorId2, assemblyGraph.nextVertexId++), assemblyGraph);
            add_edge(v2New, v3, assemblyGraph[exit], assemblyGraph);
            boost::remove_edge(exit, assemblyGraph);

            // Make a copy of our tangle Segment.
            // The copy for the first haplotype keeps its id.
            auto[newSegment, _] = add_edge(v1New, v2New, assemblyGraph[segment], assemblyGraph);
            if(i == 1) {
                assemblyGraph[newSegment].id = nextEdgeId++;
            }
        }

        // Now we can remove our Segment.
        boost::remove_edge(segment, assemblyGraph);
    }



    performanceLog << timestamp << "AssemblyGraph::makePseudo ends." << endl;
    if(debug) {
        cout << "AssemblyGraph::makePseudo ends." << endl;
    }
}



void AssemblyGraph::writePseudoAssemblyDisclaimer()
{

    const string text1 =
    "In addition to the standard assembly, a pseudo-assembly was created. "
    "A pseudo-assembly has better contiguity (higher N50), "
    "but this is achieved at the price of reduced accuracy. "
    "The pseudo-assembly can contain haplotype switches and other "
    "assembly errors. "
    "It is provided as an option because it can be useful in some applications. "
    "More reliable output is provided  by the standard assembly output. ";

    const string text2 =
        "THE PSEUDO-ASSEMBLY SHOULD NOT BE USED TO EVALUATE ASSEMBLY QUALITY.";

    cout <<
        endl << "*** PSEUDO-ASSEMBLY DISCLAIMER ***" << endl <<
        text1 << text2 << endl <<
        "*** END OF PSEUDO-ASSEMBLY DISCLAIMER" << endl << endl;

    htmlLog <<
        "<h2>Pseudo-assembly disclaimer</h2>" << text1 <<
        "<span style='color:Purple;font-weight:bold'>" << text2 << "</span>";

}
