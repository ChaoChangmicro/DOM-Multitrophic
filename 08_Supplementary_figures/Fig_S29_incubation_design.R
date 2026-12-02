# Fig S29 | Draw the source and replicate design of Figure S29.
library(ggplot2);library(grid)
p<-ggplot()+coord_cartesian(xlim=c(0,100),ylim=c(0,100),expand=FALSE)+theme_void(base_family='Arial')
box<-function(x1,x2,y1,y2,txt,fill='#E8ECEF',size=3.2){list(annotate('rect',xmin=x1,xmax=x2,ymin=y1,ymax=y2,fill=fill,colour='#555555',linewidth=.45),annotate('text',family='Arial',x=(x1+x2)/2,y=(y1+y2)/2,label=txt,size=size,lineheight=1.12))}
arrow<-function(x,xend,y,yend){annotate('segment',x=x,xend=xend,y=y,yend=yend,linewidth=.5,arrow=grid::arrow(length=unit(1.8,'mm')),colour='#555555')}
p<-p+box(1,99,93,99,'A   Experimental setup: an independent sewage-derived community','#DCE9EE',4)
p<-p+box(1,99,81,91,'Sewage inoculum to mesh screening to 1-week enrichment\n100 mL mineral medium + 1 mL inoculum per 150-mL flask\nInitial DOC ~20 mg/L; initial cell density ~10^6 cells/mL','white')
p<-p+box(1,49,62,78,'Relatively recalcitrant carbon sources\nA  Sodium lignosulfonate\nB  Humic acid\nC  Tannic acid','#FCF0D7')+box(51,99,62,78,'Relatively labile carbon sources\nD  Polyglycerol fatty acid esters\nE  Fish peptone\nF  Sucrose','#DDF0E9')
p<-p+arrow(25,25,81,78)+arrow(75,75,81,78)
p<-p+box(1,99,50,59,'20 ± 2 °C; 28 d; manual shaking twice daily\nOriginal sampling schedule: days 0, 1, 2, 4, 7, 14, 21 and 28\nIndependent triplicate bottles per time; medium blanks and inoculum controls','white',3.1)
p<-p+arrow(25,25,62,59)+arrow(75,75,62,59)
p<-p+box(1,99,42,48,'B   Data used in this manuscript','#DCE9EE',4)
p<-p+box(1,49,23,39,'Endpoint metagenomes: n = 17\nA–E: 3 biological replicates each\nF: 2 biological replicates; F-28-1 excluded\nG and H excluded from analyses\nSix taxonomic groups; CTAs / WTAs\n125 candidate KOs; 113 detected','#FCF0D7',3.1)
p<-p+box(51,99,23,39,'DOM molecular profiles: n = 12\nOne initial + one day-28 profile per treatment\nSix treatment-level changes\nThree treatment contrasts per carbon class\nRichness; Shannon; RaoQ(H/C, N/C, AImod, NOSC)','#DDF0E9',3.1)
p<-p+box(1,99,10,20,'C   Analytical pairing\nNetwork and carbon-processing genes: paired biological profiles (9 / 8)\nNetwork or genes and DOM change: treatment-matched endpoints (3 / 3)\nShared DOM values do not create additional independent molecular observations.','#E8ECEF',3.15)
p<-p+arrow(25,25,23,20)+arrow(75,75,23,20)
p<-p+annotate('text',family='Arial',x=50,y=5,label='Carbon-source classes are operational groupings; the incubation is separate from the 2023 river survey.',size=3,colour='#444444')
args <- commandArgs(trailingOnly=TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])
out <- if (length(args)) args[1] else file.path(dirname(dirname(normalizePath(gsub("~+~", " ", script, fixed = TRUE)))), "results", "figures")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
dest <- file.path(out,"Fig_S29.pdf")
if (Sys.info()[["sysname"]] == "Darwin" && capabilities("aqua")) {
    quartz(type="pdf", file=dest, family="Arial", width=9, height=8)
} else {
    cairo_pdf(dest, family="Arial", width=9, height=8)
}
print(p)
dev.off()
