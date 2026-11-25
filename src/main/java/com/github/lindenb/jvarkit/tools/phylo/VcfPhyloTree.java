/*
The MIT License (MIT)

Copyright (c) 2026 Pierre Lindenbaum

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

*/
package com.github.lindenb.jvarkit.tools.phylo;

import java.io.PrintStream;
import java.util.AbstractList;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;

import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.lang.HasName;
import com.github.lindenb.jvarkit.log.Logger;

import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFIterator;

import htsjdk.samtools.util.CloserUtil;
import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.GenotypeType;
import htsjdk.variant.variantcontext.VariantContext;
/**
BEGIN_DOC

## Example

```

```

END_DOC
 */
public class VcfPhyloTree extends Launcher
	{
	private static final Logger LOG = Logger.of(VcfPhyloTree.class);
	private static int ID_GENERATOR=0;
	
	private  final List<VariantContext> variants = new ArrayList<>();
	private  final List<Sequence> sequences = new ArrayList<>();
	
	private  class Sequence extends AbstractList<Genotype> {
		private String sample;
		Sequence(final String sample) {
			this.sample=sample;
			}
		@Override
		public Genotype get(int index) {
			return variants.get(index).getGenotype(this.sample);
			}
		@Override
		public int size() {
			return VcfPhyloTree.this.variants.size();
			}
		}
	
	private class TreeNode implements HasName {
	    private final String name;          // Sequence name or internal node label
	    private double distance  = 0.0;              // Branch length
	    TreeNode left, right;       // Children (null for leaves)

	    TreeNode(String name, double distance) {
	        this.name = name;
	        this.distance = distance;
	    	}

	    @Override
	    public String getName() {
	    	return name;
	    	}

	    public boolean isTerminal() {
	    	return left==null && right==null; 
	    	}

	    public StringBuilder toNewick(StringBuilder sb) {
	        if (!isTerminal()) {
		        sb.append("(");
		        left.toNewick(sb);
		        sb.append(",");
		        right.toNewick(sb);
		        sb.append(")");
		        }
	        sb.append( name ).append(":").append( String.format("%.4f", distance));
	        return sb;
	    	}
	    @Override
	    public String toString() {
	    	return toNewick(new StringBuilder()).append(";").toString();
	    	}
	}
	
	
	private static class OneSampleNode extends SampleNode
		{
		private final String name;
		OneSampleNode(final String name)
			{
			this.name=name;
			}
		
		@Override void printDot(final PrintStream out)
			{
			out.println("n"+this.id+"[label=\""+this.name+"\"];");
			}
		@Override
		public String toString() {
			return name;
			}
		}
	private static class MergeSampleNode extends SampleNode
		{
		private final SampleNode n1;
		private final SampleNode n2;
		private final double distance;
		MergeSampleNode(final SampleNode n1,final SampleNode n2,double distance)
			{
			this.n1=n1;
			this.n2=n2;
			this.distance=distance;
			}
		
		@Override void printDot(final PrintStream out)
			{
			n1.printDot(out);
			n2.printDot(out);
			out.println("n"+this.id+"[shape=circle,label=\""+String.format("%.2f", this.distance)+"\"];");
			out.println("n"+this.n1.id+" -> n"+ this.id+";");
			out.println("n"+this.n2.id+" -> n"+ this.id+";");
			}

		
		@Override
		public String toString() {
			return "("+n1.toString()+","+n2+":"+this.distance+")";
			}
		}

	
	private static class GTPair
		{
		private final GenotypeType t1;
		private final GenotypeType t2;
		GTPair(final GenotypeType t1,final GenotypeType t2)
			{
			if(t1.compareTo(t2)<0) {
				this.t1 = t1;
				this.t2 = t2;
				}
			else
				{
				this.t1 = t2;
				this.t2 = t1;
				}
			}
		@Override
		public int hashCode() {
			final int prime = 31;
			int result = 1;
			result = prime * result + t1.hashCode();
			result = prime * result + t2.hashCode();
			return result;
			}
		
		@Override
		public boolean equals(Object obj) {
			if (this == obj)  return true;
			if (obj == null) {return false;}
			final GTPair other = (GTPair) obj;
			return this.t1.equals(other.t1) && this.t2.equals(other.t2);
			}
		
		}
	
	private final Map<GTPair,Double> gtype2score= new HashMap<>(); 
		
	private class Call
		{
		final List<GenotypeType> genotypes;
		Call(final Genotype g)
			{
			this.genotypes = Collections.singletonList(g.getType());
			}
		Call(final Call c1,final Call c2)
			{
			this.genotypes = new ArrayList<>(c1.genotypes.size()+c2.genotypes.size());
			this.genotypes.addAll(c1.genotypes);
			this.genotypes.addAll(c2.genotypes);
			}
		
		double distance(final Call c2) {
			int n=0;
			double d=0;
			for(final GenotypeType gt1:this.genotypes)
				{
				for(final GenotypeType gt2:c2.genotypes)
					{
					final GTPair gtpair = new GTPair(gt1, gt2);
					final Double score = VcfPhyloTree.this.gtype2score.get(gtpair);
					if(score ==null) throw new RuntimeException("diff score between "+gt1+" and "+gt2+" is not defined");
					d+=score.doubleValue();
					++n;
					}
				}
			return d/n;
			}
		}
	
	
	private VcfPhyloTree()
		{
		for(GenotypeType gt1:GenotypeType.values())
			{
			for(GenotypeType gt2:GenotypeType.values())
				{
				double score=5;
				if(gt1.equals(gt2))
					{
					score=0;
					}
				final  GTPair p=new GTPair(gt1, gt2);
				this.gtype2score.put(p, score);
				}
			}
		}
	
	private boolean different_genotypes(final Genotype g1, final Genotype g2) {
		return false;
		}
	
	private double hammingDistance(final Sequence s1, Sequence s2) {
        int diffs = 0;
        for (int i = 0; i < s1.size(); i++) {
            if (different_genotypes(s1.get(i),s2.get(i))) {
            	diffs++;
            	}
        	}
        return (double) diffs / s1.size();
    	}

	 private static double jukesCantor(double p) {
        if (p >= 0.75) return Double.POSITIVE_INFINITY; // Max divergence
        return -0.75 * Math.log(1 - (4.0 / 3.0) * p);
	    }
	  
    public  double[][] computeDistanceMatrix(List<Sequence> sequences) {
        final int n = sequences.size();
        final double[][] dist = new double[n][n];
        for (int x = 0; x < n; x++) {
            dist[x][x] = 0;
            for (int y = x + 1; y < n;y++) {
                double p = hammingDistance(sequences.get(x), sequences.get(y));
                dist[x][y] = dist[y][x] = jukesCantor(p);
            }
        }
        return dist;
    }
		
    /**
     * Build a phylogenetic tree using Neighbor-Joining algorithm.
     * 
     * @param sequences List of aligned DNA sequences
     * @return Root TreeNode of the phylogenetic tree
     */
    public static TreeNode buildNJTree(List<Sequence> sequences) {
        int n = sequences.size();
        if (n < 2) throw new IllegalArgumentException("Need at least 2 sequences");

        // 1. Compute distance matrix
        double[][] D = DistanceCalculator.computeDistanceMatrix(sequences);

        // Track active nodes (merge leaves as we build tree)
        Map<Integer, TreeNode> nodeMap = new LinkedHashMap<>();
        for (int i = 0; i < n; i++) {
            nodeMap.put(i, new TreeNode(sequences.get(i).getName(), 0, true));
        }


    List<Integer> activeNodes = new ArrayList<>(nodeMap.keySet());

    // 2. Iteratively join closest neighbors
    while (activeNodes.size() > 2) {
        int sz = activeNodes.size();
        
        // Compute row sums
        double[] r = new double[sz];
        for (int i = 0; i < sz; i++) {
            for (int j = 0; j < sz; j++) {
                r[i] += D[activeNodes.get(i)][activeNodes.get(j)];
            }
        }

        // Find pair (i,j) minimizing Q(i,j)
        int bestI = -1, bestJ = -1;
        double minQ = Double.MAX_VALUE;
        for (int i = 0; i < sz; i++) {
            for (int j = i + 1; j < sz; j++) {
                double Q = (sz - 2) * D[activeNodes.get(i)][activeNodes.get(j)] - r[i] - r[j];
                if (Q < minQ) {
                    minQ = Q;
                    bestI = i;
                    bestJ = j;
                }
            }
        }

        // 3. Create new internal node
        int i = activeNodes.get(bestI);
        int j = activeNodes.get(bestJ);
        int newNodeId = nodeMap.size();
        String nodeName = "Node" + newNodeId;

        double L_i = 0.5 * D[i][j] + 0.5 * (r[i] - r[j]) / (sz - 2);
        double L_j = D[i][j] - L_i;

        nodeMap.put(newNodeId, new TreeNode(nodeName, 0, false));

        // Attach children with branch lengths
        nodeMap.get(newNodeId).setLeft(nodeMap.get(i));
        nodeMap.get(newNodeId).getLeft().length = L_i;
        nodeMap.get(newNodeId).setRight(nodeMap.get(j));
        nodeMap.get(newNodeId).getRight().length = L_j;

        // Remove joined nodes, add new internal node
        activeNodes.remove(bestJ);
        activeNodes.remove(bestI);
        activeNodes.add(newNodeId);

        // Update distance matrix for new node
        for (Integer k : activeNodes) {
            if (!k.equals(newNodeId)) {
                double dist = (D[i][k] + D[j][k] - D[i][j]) / 2.0;
                D[newNodeId][k] = D[k][newNodeId] = dist;
            }
        }
    }

    // 4. Join last two nodes
    int finalI = activeNodes.get(0);
    int finalJ = activeNodes.get(1);
    int rootId = nodeMap.size();
    TreeNode root = new TreeNode("Root", 0, false);
    
    double halfDist = D[finalI][finalJ] / 2.0;
    root.setLeft(nodeMap.get(finalI));
    root.getLeft().length = halfDist;
    root.setRight(nodeMap.get(finalJ));
    root.getRight().length = halfDist;

    return root;
}
	
	@Override
	public int doWork(final List<String> args) {
		
		
		try(VCFIterator iter= super.openVCFIterator(oneFileOrNull(args))) {
			final VCFHeader header= iter.getHeader();
			sequences= iter.getHeader().getSampleNamesInOrder().
					stream().map(S->new Sequence(S)).
					forEach(S->sequences.add(S))
					;
			if(sequences.size()<2)
				{	
				LOG.error("expected at least 2 samples in input");
				return -1;
				}
			while(iter.hasNext())
				{
				final VariantContext ctx=iter.next();
				final int n_nocall = (int) ctx.getGenotypes().stream().filter(G->G.isNoCall()).count();
				final int n_homref = (int) ctx.getGenotypes().stream().filter(G->G.isHomRef()).count();
				if(n_nocall + n_homref == ctx.getNSamples()) continue;
				this.variants.add(row);
				}
			
			}
		if(variants.isEmpty())
			{	
			LOG.error("no variants in input");
			return -1;
			}
		
			
			while(samplesNodes.size()>1)
				{
				LOG.info("Iteration N="+samplesNodes.size()+" / variants:"+variants.size());
				int best_x1 = -1;
				int best_x2 = -1;
				double best_distance=-1;
				for(int x1=0;x1+1 < samplesNodes.size();++x1)
					{
					for(int x2=x1+1;x2 < samplesNodes.size();++x2)
						{	
						double distance=0;
						for(final List<Call> row:  variants)
							{
							final Call c1 = row.get(x1);
							final Call c2 = row.get(x2);
							distance += c1.distance(c2);
							}
						if(best_distance==-1 || best_distance > distance)
							{
							best_distance=distance;
							best_x1 = x1;
							best_x2 = x2;
							}
						}
					}
				
				final List<SampleNode> newSampleNodes = new ArrayList<>(samplesNodes.size()-1);
				for(int x1=0;x1 < samplesNodes.size();++x1)
					{
					if(x1==best_x1 || x1==best_x2) continue;
					newSampleNodes.add(samplesNodes.get(x1));
					}
				
				LOG.info("Merging\n\t"+samplesNodes.get(best_x1)+"\nand\n\t"+samplesNodes.get(best_x2)+"\ndistance\n\t"+best_distance);

				
				newSampleNodes.add(new MergeSampleNode(
						samplesNodes.get(best_x1),
						samplesNodes.get(best_x2),
						best_distance)
						);
				
				for(int y=0;y< variants.size();++y)
					{
					final List<Call> row = variants.get(y);
					final List<Call> newrow = new ArrayList<>(samplesNodes.size()-1);
					for(int x1=0;x1 < samplesNodes.size();++x1)
						{
						if(x1==best_x1 || x1==best_x2) continue;
						newrow.add(row.get(x1));
						}
					newrow.add(new Call(row.get(best_x1),row.get(best_x2)));
					variants.set(y, newrow);
					}
				samplesNodes.clear();
				samplesNodes.addAll(newSampleNodes);
				
				}
			
			System.out.println("digraph G {");
			samplesNodes.get(0).printDot(System.out);
			System.out.println("}");
			
			}
			LOG.info("Done");
			return 0;
			}
		catch(final Throwable err)
			{
			LOG.error(err);
			return -1;
			}
		
		}
	public static void main(String[] args) {
		new VcfPhyloTree().instanceMainWithExit(args);
		}
	}
