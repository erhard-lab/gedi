package gedi.preprocess.readmapping;

/**
 * What to do with a reference in a mapping pipeline.
 * Genomic (old names: Both, Transcriptomic) and spike are mapped and analysed; abundant (the sample's own
 * abundant RNAs such as rRNA and tRNA; old name: rRNA) and foreign (sequences from elsewhere such as
 * Mycoplasma; old name: contaminant) are only used to remove reads before mapping.
 * The old names stay valid; the short read (bowtie) templates still distinguish Genomic, Transcriptomic and Both.
 */
public enum ReferenceType {

	Genomic(3,false),Transcriptomic(2,true),Both(4,false),rRNA(1,true),contaminant(1,false),spike(3,false),abundant(1,true),foreign(1,false);
	
	public int prio;
	public boolean norc;
	private ReferenceType(int prio, boolean norc) {
		this.prio = prio;
		this.norc = norc;
	}
	
	/** Mapped and analysed (as opposed to: only used to remove reads) */
	public boolean isMapped() {
		return prio>1;
	}
	
	/** Resolves the old names: rRNA is abundant, contaminant is foreign, Both and Transcriptomic are Genomic */
	public ReferenceType canonical() {
		switch (this) {
		case rRNA: return abundant;
		case contaminant: return foreign;
		case Both: case Transcriptomic: return Genomic;
		default: return this;
		}
	}
	
}
