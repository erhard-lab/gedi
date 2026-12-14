#!/usr/bin/env Rscript

# input:   table Condition, Codon, Offset, Value (mean normalized activity at the P site, when Codon is Offset codons away)
# output:  pdf: heatmaps (codon x offset) comparing replicate groups, then one page per codon
# aoutput: png: codon in the A site (offset 1), one dot per condition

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

# mean per group
m=aggregate(Value~Group+Codon+Offset,c,mean)

heatmap=function(d,title) {
	lim=max(0.5,quantile(abs(d$lfc[is.finite(d$lfc)]),0.995))
	d$lfc=pmax(-lim,pmin(lim,d$lfc))
	ggplot(d,aes(Offset,Codon,fill=lfc))+geom_tile()+
		scale_fill_gradient2(low="#2166AC",mid="white",high="#B2182B",midpoint=0,limits=c(-lim,lim),name="log2")+
		scale_x_continuous(breaks=obreaks,labels=olabels,expand=c(0,0))+scale_y_discrete(labels=labels,expand=c(0,0))+
		theme_bw()+theme(text=element_text(size=18),axis.text.y=element_text(size=9,family="mono"),panel.grid=element_blank())+
		xlab("Position relative to ribosome")+ylab(NULL)+ggtitle(title)
}

pdf(output,width=12,height=14)
if (has.groups) {
	r=m[m$Group==ref,c("Codon","Offset","Value")]; names(r)[3]="Ref"
	for (g in levels(c$Group)[-1]) {
		d=merge(m[m$Group==g,],r)
		d$lfc=log2(d$Value/d$Ref)
		print(heatmap(d,paste0("Normalized codon activity, ",g," / ",ref)))
	}
} else {
	d=m; d$lfc=log2(d$Value)
	print(heatmap(d,"Normalized codon activity"))
}
dev.off()

pdf(sub("\\.pdf$",".codons.pdf",output),width=12)
for (codon in codons) {
	print(ggplot(c[c$Codon==codon,],aes(Offset,log2(Value),color=Condition))+geom_line()+theme_bw()+theme(text=element_text(size=24))+geom_hline(yintercept=0)+scale_x_continuous(breaks=obreaks,labels=olabels)+xlab("Position relative to ribosome")+ylab("Normalized codon activity")+ggtitle(labels[codon]))
}
dev.off()

# A site: one dot per condition; with groups relative to the mean of the reference group
a=c[c$Offset==1,]
if (has.groups) {
	r=m[m$Group==ref & m$Offset==1,c("Codon","Value")]; names(r)[2]="Ref"
	a=merge(a,r)
	a$y=log2(a$Value/a$Ref)
	ylab=paste0("log2 activity relative to the mean of ",ref)
} else {
	a$y=log2(a$Value)
	ylab="log2 normalized codon activity"
}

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
if (has.groups) {
	tests=group.tests(a,"Codon")
	write.table(tests[order(tests$p),],sub("\\.png$",".tsv",aoutput),sep="\t",quote=FALSE,row.names=FALSE)
	sig=unique(as.character(tests$Codon[!is.na(tests$FDR) & tests$FDR<0.1]))
	dlabels=setNames(paste(ifelse(names(labels) %in% sig,"*"," "),labels),names(labels))
	subtitle="* FDR<10% (t test vs reference group, Benjamini-Hochberg)"
}
a$Color=if (has.groups) a$Group else factor(a$Condition,levels=conditions)
# replicate (the part of the name that was removed to get the group) as shape
a$Replicate=if (has.groups) sub("^.*[._]","",a$Condition) else "all"
a$Replicate=factor(a$Replicate,levels=if (has.groups) unique(sub("^.*[._]","",conditions)) else "all")
shapes=rep(c(16,17,15,18,3,4,8,1,2,0,5,6),length.out=nlevels(a$Replicate))
png(aoutput,width=700,height=1300)
print(ggplot(a,aes(y,Codon,color=Color,shape=Replicate))+geom_vline(xintercept=0,color="grey50")+geom_point(size=3.5,alpha=0.85)+
	scale_y_discrete(labels=dlabels)+scale_color_brewer(palette="Dark2",name=NULL)+
	scale_shape_manual(values=shapes,name=NULL,guide=if (has.groups) "legend" else "none")+
	theme_bw()+theme(text=element_text(size=22),axis.text.y=element_text(size=13,family="mono"),panel.grid.major.x=element_blank(),panel.grid.minor=element_blank(),legend.position="top")+
	xlab(ylab)+ylab(NULL)+ggtitle("Codon in the A site",subtitle=subtitle))
dev.off()
