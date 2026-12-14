package gedi.riboseq.analysis;

import java.io.IOException;
import java.util.function.Function;

import gedi.core.genomic.Genomic;
import gedi.core.region.ArrayGenomicRegion;
import gedi.riboseq.javapipeline.PriceParameterSet;
import gedi.startup.PriceStartUp;
import gedi.util.FileUtils;
import gedi.util.datastructure.array.NumericArray;
import gedi.util.io.text.LineWriter;
import gedi.util.program.GediParameter;
import gedi.util.program.parametertypes.IntParameterType;
import gedi.util.r.RRunner;

/**
 * Like {@link CodonUsagePriceAnalysis}, but in addition to the P sites in the frame of the annotated CDS (frame 0), 
 * the P sites shifted by one nucleotide upstream (frame -1) and downstream (frame +1) are counted.
 * 
 * For each codon position p of the CDS (in frame), each frame f in {-1,0,1} and each offset o, the activity at 
 * nucleotide 3p+f (normalized by the mean in-frame activity per codon of this CDS) is counted for the
 * (in-frame) codon at position p+o. Thus, a negative offset means that the codon is upstream of the ribosome: 
 * if ribosomes change the frame at a codon, the activity in frame -1 or +1 increases at all negative offsets of this codon.
 * 
 * @author erhard
 *
 */
public class CodonFramePriceAnalysis extends MetaGenePriceAnalysis<String> {

	/**
	 * For auto inclusion in {@link PriceStartUp}
	 */
	public static final String name = "codonframe";
	public static final Function<PriceParameterSet,GediParameter[]> params = set->new GediParameter[] {
		set.genomic,
		new GediParameter<Integer>(set, name+"-upstream", "Number of codons upstream of the ribosome to consider", false, new IntParameterType(),10),
		new GediParameter<Integer>(set, name+"-downstream", "Number of codons downstream of the ribosome to consider", false, new IntParameterType(),10),
		new GediParameter<Integer>(set, name+"-excludeStart", "Number of codons after the start codon to exclude", false, new IntParameterType(),15),
		new GediParameter<Integer>(set, name+"-excludeStop", "Number of codons before the stop codon to exclude", false, new IntParameterType(),15)
	};
	
	private static final int[] FRAMES = {-1,0,1};
	
	private Genomic genomic;
	private int excludeStart;
	private int excludeStop;
	private int upstream;
	private int downstream;
	
	public CodonFramePriceAnalysis(String[] conditions, PriceParameterSet param) throws IOException {
		super(conditions,"Codon\tOffset\tFrame");
		genomic=param.genomic.get();
		this.upstream = (Integer)param.get(name+"-upstream").get();
		this.downstream = (Integer)param.get(name+"-downstream").get();
		this.excludeStart = (Integer)param.get(name+"-excludeStart").get();
		this.excludeStop = (Integer)param.get(name+"-excludeStop").get();
	}


	@Override
	public void process(MajorIsoform data, LineWriter out, NormalizingCounter<String>[] ctx) {
		
		ArrayGenomicRegion orf = data.getOrf(0); // induced on the transcript, without stop codon
		int ncodons = orf.getTotalLength()/3;
		int from = excludeStart+1;
		int to = ncodons-excludeStop; // exclusive
		if (to<=from) return;
		
		// mean in-frame activity per codon in the considered part of the CDS, per condition
		double[] mean = new double[conditions.length];
		for (int p=from; p<to; p++) {
			NumericArray a = data.getActivity(orf.map(p*3));
			if (a!=null) 
				for (int i=0; i<mean.length; i++)
					mean[i]+=a.getDouble(i);
		}
		for (int i=0; i<mean.length; i++)
			mean[i]/=to-from;
		
		String fseq = genomic.getSequence(data.getTranscript()).toString();
		
		// the codons of the CDS
		String[] codons = new String[ncodons];
		for (int p=0; p<ncodons; p++) {
			int s = orf.map(p*3);
			codons[p] = fseq.substring(s,s+3); // the orf is contiguous on the transcript
		}
		
		for (int p=from; p<to; p++) {
			int tpos = orf.map(p*3);
			for (int f : FRAMES) {
				NumericArray a = data.getActivity(tpos+f);
				for (int off=-upstream; off<=downstream; off++) {
					int cp = p+off;
					if (cp<0 || cp>=ncodons) continue;
					String key = codons[cp]+"\t"+off+"\t"+f;
					for (int i=0; i<conditions.length; i++) 
						if (mean[i]>0)
							ctx[i].count(key,a==null?0:a.getDouble(i)/mean[i]); 
				}
			}
		}
	}


	@Override
	public void plot(String data, String prefix) throws IOException {
		RRunner r = new RRunner(FileUtils.getFullNameWithoutExtension(data)+".R");
		r.set("prefix",prefix);
		r.set("output",FileUtils.getFullNameWithoutExtension(data)+".pdf");
		r.set("doutput",FileUtils.getFullNameWithoutExtension(data)+".shift.png");
		r.set("input",data);
		r.addSource(getClass().getResourceAsStream("/resources/R/codonframe.R"));
		r.run(true);
	}
	
}
