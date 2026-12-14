#!/usr/bin/env Rscript

# input:   table Condition, Codon, Offset, Frame, Value: mean normalized activity of P sites in frame -1, 0 or +1
#          (relative to the annotated CDS), when Codon (in frame) is Offset codons away from the P site.
#          Negative offsets: the codon is upstream of the ribosome, i.e. the ribosome has already decoded it.
# output:  pdf: heatmaps (codon x offset) of the activity in each frame
# doutput: png: per codon and frame, activity of ribosomes that have passed the codon (codon 2 or more codons upstream
#          of the P site) vs ribosomes that have not reached it yet (codon 2 or more codons downstream)
#          (a frameshift at a codon: frame 0 goes down and frame -1 or +1 goes up after the codon)

library(ggplot2)

c=read.delim(input,stringsAsFactors=FALSE)
conditions=unique(c$Condition)

# replicate groups: condition name without its last .x or _x part (WT1.A, WT1.B -> WT1); first group is the reference
group.of=function(n) { g=sub("[._][^._]+$","",n); if (length(unique(g))<2 || length(unique(g))==length(n)) g=rep("all",length(n)); g }
groups=setNames(group.of(conditions),conditions)
c$Group=factor(groups[c$Condition],levels=unique(groups))
has.groups=nlevels(c$Group)>1
ref=levels(c$Group)[1]

# codons ordered by amino acid
bases=c("T","C","A","G")
grid=expand.grid(third=bases,second=bases,first=bases,stringsAsFactors=FALSE)
code=setNames(strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG","")[[1]],paste0(grid$first,grid$second,grid$third))
codons=unique(c$Codon)
aa=ifelse(codons %in% names(code),code[codons],"?")
codons=codons[order(aa,codons)]
labels=setNames(paste(codons,ifelse(codons %in% names(code),code[codons],"?")),codons)
c$Codon=factor(c$Codon,levels=rev(codons))

offsets=sort(unique(c$Offset))
obreaks=c(seq(min(offsets),-5,by=5),-1,0,1,seq(5,max(offsets),by=5))
olabels=c(seq(min(offsets),-5,by=5),"E","P","A",seq(5,max(offsets),by=5))
frame.levels=c("frame -1","frame 0","frame +1")
frame.label=function(f) factor(frame.levels[f+2],levels=frame.levels)

pseudo=0.01
c$y=log2(c$Value+pseudo)

heatmap=function(d,title,legend,symmetric=TRUE) {
	v=d$z[is.finite(d$z)]
	if (symmetric) {
		lim=max(0.5,quantile(abs(v),0.995))
		d$z=pmax(-lim,pmin(lim,d$z))
		fill=scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",midpoint=0,limits=c(-lim,lim),name=legend)
	} else {
		lim=quantile(v,c(0.005,0.995))
		d$z=pmax(lim[1],pmin(lim[2],d$z))
		fill=scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",midpoint=median(v),limits=lim,name=legend)
	}
	ggplot(d,aes(Offset,Codon,fill=z))+geom_tile()+fill+facet_wrap(~frame.label(Frame))+
		scale_x_continuous(breaks=obreaks,labels=olabels,expand=c(0,0))+scale_y_discrete(labels=labels,expand=c(0,0))+
		theme_bw()+theme(text=element_text(size=18),axis.text.x=element_text(size=11),axis.text.y=element_text(size=9,family="mono"),panel.grid=element_blank())+
		xlab("Position of the codon relative to the ribosome")+ylab(NULL)+ggtitle(title)
}

# mean per group, codon, offset and frame
m=aggregate(Value~Group+Codon+Offset+Frame,c,mean)

pdf(output,width=20,height=14)
if (has.groups) {
	r=m[m$Group==ref,c("Codon","Offset","Frame","Value")]; names(r)[4]="Ref"
	for (g in levels(c$Group)[-1]) {
		d=merge(m[m$Group==g,],r)
		d$z=log2((d$Value+pseudo)/(d$Ref+pseudo))
		print(heatmap(d,paste0("Normalized codon activity per frame, ",g," / ",ref),"log2"))
	}
}
# per group: each frame relative to its own median, as the frames have different levels
for (g in levels(c$Group)) {
	d=m[m$Group==g,]; d$z=log2(d$Value+pseudo)
	d$z=d$z-ave(d$z,d$Frame,FUN=median)
	print(heatmap(d,paste0("Normalized codon activity per frame (relative to the median of the frame)",if (has.groups) paste0(", ",g) else ""),"log2"))
}
dev.off()

# per codon and frame: activity after decoding the codon (offsets < -1) vs before (offsets > 1)
side=ifelse(c$Offset< -1,"after",ifelse(c$Offset>1,"before",NA))
s=aggregate(Value~Condition+Group+Codon+Frame+side,cbind(c[,c("Condition","Group","Codon","Frame","Value")],side=side)[!is.na(side),],mean)
s=reshape(s,idvar=c("Condition","Group","Codon","Frame"),timevar="side",direction="wide")
s$y=log2((s$Value.after+pseudo)/(s$Value.before+pseudo))

# t test of each group against the reference group per codon (on the log2 values), BH over all tests
group.tests=function(d,by) {
	re=NULL
	for (k in split(d,d[by],drop=TRUE)) {
		x=k$y[k$Group==ref]
		for (g in setdiff(levels(k$Group),ref)) {
			v=k$y[k$Group==g]
			p=if (length(x)>1 && length(v)>1) tryCatch(t.test(v,x)$p.value,error=function(e) NA) else NA
			re=rbind(re,data.frame(k[1,by,drop=FALSE],Group=g,Reference=ref,Difference=mean(v)-mean(x),p=p))
		}
	}
	re$FDR=p.adjust(re$p,method="BH")
	re
}

dlabels=labels
subtitle=NULL
stars=NULL
xlab=paste0("log2 activity 2-",-min(offsets)," codons after / 2-",max(offsets)," codons before the codon")
if (has.groups) {
	tests=group.tests(s,c("Codon","Frame"))
	write.table(tests[order(tests$p),],sub("\\.png$",".tsv",doutput),sep="\t",quote=FALSE,row.names=FALSE)
	issig=!is.na(tests$FDR) & tests$FDR<0.1
	sig=unique(as.character(tests$Codon[issig]))
	dlabels=setNames(paste(ifelse(names(labels) %in% sig,"*"," "),labels),names(labels))
	stars=unique(tests[issig,c("Codon","Frame")])   # to mark the frame within the plot
	subtitle="* FDR<10% (t test vs reference group, Benjamini-Hochberg over codons and frames)"
	r=aggregate(y~Codon+Frame,s[s$Group==ref,],mean); names(r)[3]="Ref"
	s=merge(s,r)
	s$y=s$y-s$Ref
	xlab=paste0(xlab,",\nrelative to the mean of ",ref)
}
s$Color=if (has.groups) s$Group else factor(s$Condition,levels=conditions)
s$Replicate=if (has.groups) sub("^.*[._]","",s$Condition) else "all"
s$Replicate=factor(s$Replicate,levels=if (has.groups) unique(sub("^.*[._]","",conditions)) else "all")
shapes=rep(c(16,17,15,18,3,4,8,1,2,0,5,6),length.out=nlevels(s$Replicate))

png(doutput,width=1500,height=1350)
g=ggplot(s,aes(y,Codon,color=Color,shape=Replicate))+geom_vline(xintercept=0,color="grey50")+geom_point(size=3.5,alpha=0.85)
if (!is.null(stars) && nrow(stars)>0) g=g+geom_text(data=stars,aes(x=-Inf,y=Codon),label="*",hjust=-0.3,vjust=0.75,size=9,inherit.aes=FALSE)
print(g+
	facet_wrap(~frame.label(Frame))+
	scale_y_discrete(labels=dlabels)+scale_color_brewer(palette="Dark2",name=NULL)+
	scale_shape_manual(values=shapes,name=NULL,guide=if (has.groups) "legend" else "none")+
	theme_bw()+theme(text=element_text(size=22),axis.text.y=element_text(size=13,family="mono"),panel.grid.major.x=element_blank(),panel.grid.minor=element_blank(),legend.position="top")+
	xlab(xlab)+ylab(NULL)+ggtitle("Ribosomes downstream vs upstream of the codon, per frame",subtitle=subtitle))
dev.off()
