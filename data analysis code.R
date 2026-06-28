#ggualluvial
setwd('C:/Users/Fuyu Shi/Desktop/bar/ggalluvial/season/1')
library("reshape2", quietly=T, warn.conflicts=F)
library("ggalluvial")
library("ggplot2")
library("RColorBrewer")
main_theme = theme(panel.background=element_blank(),
                   panel.grid=element_blank(),
                   axis.line.x=element_line(size=1, colour="black"),
                   axis.line.y=element_line(size=1, colour="black"),
                   axis.ticks=element_line(color="black"),
                   axis.text=element_text(color="black", size=18),
                   legend.position="right",
                   legend.background=element_blank(),
                   legend.key=element_blank(),
                   legend.text= element_text(size=13),
                   text=element_text(family="sans", size=18))
design = read.table("design1.txt", header=T, row.names= 1, sep="\t")
otu_table = read.delim("grass_otu_table.txt", row.names= 1,  header=T, sep="\t")
taxonomy = read.delim("rep_seqs_tax.txt", row.names= 1,header=F, sep="\t")
colnames(taxonomy) = c("kingdom","phylum","class","order","family","genus","species")
idx = taxonomy$family == "f__"
taxonomy$full=as.character(taxonomy$family) 
taxonomy[idx,]$full=as.character(taxonomy[idx,]$family)
tax_count = merge(taxonomy, otu_table, by="row.names")
tax_count_sum = aggregate(tax_count[,-(1:9)], by=tax_count[9], FUN=sum) # mean
rownames(tax_count_sum) = tax_count_sum$full
tax_count_sum = tax_count_sum[,-1]
per = t(t(tax_count_sum)/colSums(tax_count_sum,na=T)) * 100 # normalization to total 100

mean_sort = per[(order(-rowSums(per))), ] # decrease sort
colSums(mean_sort)

mean_sort=as.data.frame(mean_sort)
mean_sort=mean_sort[rownames(mean_sort)!=" c__unknown",]
other = colSums(mean_sort[14:dim(mean_sort)[1], ])
mean_sort = mean_sort[1:(14-1), ]
mean_sort = rbind(mean_sort,other)
rownames(mean_sort)[14] = c("Others")

b=c("Others"," f__unknown")
mean_sort1=mean_sort[rownames(mean_sort)[!rownames(mean_sort)%in%b],]
100-apply(mean_sort1,2,sum)
others=100-apply(mean_sort1,2,sum)
others=t(as.data.frame(others))
mean_sort=rbind(mean_sort1,others)




write.table(mean_sort, file="Top14family_grass_RosFamily_14.txt", append = F, sep="\t", quote=F, row.names=T, col.names=T)

topN=rownames(mean_sort)


sub_design = subset(design,Season %in% c("Spring","Summer","Autumn","Winter") )


sub_design$group=sub_design$Season


sub_design$group  = factor(sub_design$group, levels=c("Spring","Summer","Autumn","Winter"))


print(paste("Number of group: ",length(unique(sub_design$group)),sep="")) # show group numbers


idx = rownames(sub_design) %in% colnames(mean_sort) 
sub_design = sub_design[idx,]
mean_sort = mean_sort[, rownames(sub_design)] # reorder according to design


mean_sort$family = rownames(mean_sort)

data_all = as.data.frame(melt(mean_sort, id.vars=c("family")))

data_all = merge(data_all, sub_design[c("group")], by.x="variable", by.y = "row.names")



p = ggplot(data_all, aes(x=variable, y = value, fill = family )) + 
  geom_bar(stat = "identity",position="fill", width=1)+ 
  scale_y_continuous(labels = scales::percent) + 
  facet_grid( ~ group, scales = "free_x", switch = "x") +  main_theme +
  theme(axis.ticks.x = element_blank(), legend.position="top", axis.text.x = element_blank(), strip.background = element_blank())+
  xlab("Groups")+ylab("Percentage (%)")           

p





mat = mean_sort[,1:(dim(mean_sort)[2]-1)]

mat_t = t(mat)

mat_t2 = merge(sub_design[c("group")], mat_t, by="row.names")

mat_t2 = mat_t2[,-1]

mat_mean = aggregate(mat_t2[,-1], by=mat_t2[1], FUN=mean) # mean
mat_mean_final = do.call(rbind, mat_mean)[-1,]


geno = mat_mean$group
colnames(mat_mean_final) = geno
mat_mean_final = as.data.frame(mat_mean_final)
mat_mean_final$family = rownames(mat_mean_final)

# Table transform
data_all = as.data.frame(melt(mat_mean_final, id.vars=c("family")))
d1=data_all[data_all[,2]=="Spring",]
d11=d1[,2:3]
rownames(d11)=d1[,1]
d111=d11[order(-d11$value),]
d1111=data.frame(family=rownames(d111),d111)
d2=data_all[data_all[,2]=="Summer",]
d22=d2[,2:3]
rownames(d22)=d2[,1]
d222=d22[rownames(d111),]
d2222=data.frame(family=rownames(d111),d222)
d3=data_all[data_all[,2]=="Autumn",]
d33=d3[,2:3]
rownames(d33)=d3[,1]
d333=d33[rownames(d111),]
d3333=data.frame(family=rownames(d111),d333)
d4=data_all[data_all[,2]=="Winter",]
d44=d4[,2:3]
rownames(d44)=d4[,1]
d444=d44[rownames(d111),]
d4444=data.frame(family=rownames(d111),d444)

#data_all=data.frame(
#                    family=rep(d1111$family,4),
#                    variable=factor(
#                                   c(
#                                      as.character(d1111$variable),
#                                      as.character(d2222$variable),
#                                      as.character(d3333$variable),
#                                      as.character(d4444$variable)
#                                      )
#                                   ),
#                    value=c(d1111$value,d2222$value,d3333$value,d4444$value)
#                    )


data_all=rbind(d1111,d2222,d3333,d4444)
p = ggplot(data_all, aes(x=variable, y = value, fill = family )) + 
  geom_bar(stat = "identity",position="fill", width=0.7)+ 
  scale_y_continuous(labels = scales::percent) + 
  xlab("Groups")+ylab("Percentage (%)")+main_theme+ theme(axis.text.x = element_text(angle = 45, hjust = 1)) 
p


Family=factor(data_all$family,level=rownames(d111))
#Variable=factor(as.character(data_all$variable))#,level=c("spring","summer","autumn","winter")
#ff=data_all$variable
#levels(ff)=c("spring","summer","autumn","winter")

colourCount = length(unique(mtcars$hp))
getPalette = colorRampPalette(brewer.pal(9, "Set3"))

col1 = rgb(250/255,60/255,60/255)
col2 = rgb(0/255,220/255,0/255)
col3 = rgb(30/255,60/255,255/255)
col4 = rgb(0/255,200/255,200/255)
col5 = rgb(240/255,0/255,130/255)
col6 = rgb(230/255,220/255,50/255)
col7 = rgb(240/255,130/255,40/255)
col8 = rgb(160/255,0/255,200/255)
col9 = rgb(160/255,230/255,50/255)
col10 = rgb(0/255,160/255,255/255)
col11 = rgb(230/255,175/255,45/255)
col12 = rgb(0/255,210/255,140/255)
col13 = rgb(247/255,153/255,209/255)

color <- c(col1,col2,col4,col6,col5,col3,col9,col7,col8,col10,col12,col11,col13)

p = ggplot(data = data_all, aes(x = data_all$variable, y = value,alluvium = Family), order(Polygonaceae,Rosaceae,Cyperaceae,Gramineae,Compositae,Ranunculaceae,Leguminosae,Salicaceae,Scrophulariaceae,Others)) +
  geom_alluvium(aes(fill = Family, colour = Family), alpha = .7,size=0) +
  main_theme + theme(axis.text.x = element_text( hjust = 0.5)) +
  ylab("Relative abundance (%)")+xlab("Season")+
  theme(axis.title=element_text(face="bold",size="10")) +
  ggtitle("Family changes among seasons under trans-humance management")+
  scale_fill_manual(values =color)
p

#Indicator species

install.packages("indicspecies")

library(indicspecies)

#In this case, I have one column called “season”, that contains the information for grouping my samples into “spring”,“summer”,"autumn","winter" categories. Next I want to create a data frame with all my abundance data, and a vector that contains the information from the “season” column:

pc = read.csv("C:/Users/Fuyu Shi/Desktop/bar/Indicator species/grass.csv", header= TRUE)
#Because my abundance data starts in the 3rd column of my original “pc” data frame. I put a “3” in the code above. Change this number to match the column where your abundance data starts. Also change “season” to whatever you have called your grouping variable.
abund = pc[,3:ncol(pc)]
#Next we can run the indicator species command:

time = pc$Season
#multipatt is the name of the command from the indicspecies package. The mulitpatt command results in lists of species that are associated with a particular group of samples. If your group has more than 2 categories, multipatt will also identify species that are statistically more abundant in combinations of categories.

#The parameters for multipatt are as follows:

#  the community abundance matrix:"abund"
#the vector that contains your sample grouping information: "season"
#the function that multipatt is using to identify indicator species: func = "r.g"
#the number of permutations used in the statistical test: control = how(nperm=9999)


inv = multipatt(abund, time, func = "r.g", control = how(nperm=9999))
summary(inv)




install.packages("tidyverse") 

if(!require(devtools))	install.packages("devtools") devtools::install_github("kassambara/ggpubr") 
install.packages("dplyr")
install.packages("ggpubr") 

library("ggplot2")
library("ggpubr")
library("tidyverse")

library("readr") 
library("dplyr")


data=read.table("C:/Users/Fuyu Shi/Desktop/bar/indicator species/grass.txt",header=TRUE)  
theme_set(theme_pubr())
#df	<-	data	%>%	group_by(plant)	%>%	summarise(counts	=	n())
#rownames(df)=df[1,]
#df=c(df,stat)
df	<-	data	%>%	arrange(desc(plant))	%>%	mutate(plant=plant, Indicator_value=Indicator_value) 

df$plant <- factor(df$plant,levels=c("Rosaceae","Salicaceae","Elaeagnaceae","Scrophulariaceae","Compositae","Gramineae","Leguminosae","Gentianaceae","Polygonaceae","Umbelliferae","Cyperaceae","Ranunculaceae"))
head(df,	4) 

par(mar=c(4,6,2,20))
col1 = rgb(250/255,60/255,60/255)
col2 = rgb(0/255,220/255,0/255)
col3 = rgb(30/255,60/255,255/255)
col4 = rgb(0/255,200/255,200/255)
col5 = rgb(240/255,0/255,130/255)
col6 = rgb(230/255,220/255,50/255)
col7 = rgb(240/255,130/255,40/255)
col8 = rgb(160/255,0/255,200/255)
col9 = rgb(160/255,230/255,50/255)
col10 = rgb(0/255,160/255,255/255)
col11 = rgb(230/255,175/255,45/255)
col12 = rgb(0/255,210/255,140/255)
col13 = rgb(247/255,153/255,209/255)

color <- c(col1,col2,col4,col6,col5,col3,col9,col7,col8,col10,col12,col11,col13)
color <- c(col1,col2,col3,col4,col5,col6,col7,col8,col15,col16,col10)

mydata<-read.csv("C:/Users/Fuyu Shi/Desktop/bar/indicator species/grass_family_vertical.csv",sep=",",na.strings="NA",stringsAsFactors=FALSE)

mydata$family <- factor(mydata$family,levels=c("Gentianaceae","Leguminosae","Gramineae","Compositae","Scrophulariaceae","Elaeagnaceae","Salicaceae","Ranunculaceae","Cyperaceae","Umbelliferae","Rosaceae","Polygonaceae"))
head(mydata,	4) 
color <- c(col1,col2,col4,col6,col5,col3,col9,col7,col8,col10,col12,col11,col13)

ggplot(mydata, aes(Indicator_value, family)) +
  geom_segment(aes(x=0, 
                   xend=Indicator_value,
                   y=family, 
                   yend=family),color	=	"lightgray",	size	=	1	)+
  geom_point(aes(color	=	family),	size	=	19, shape = 19)+
  scale_x_continuous(limits = c(0,1))+theme_classic()+
  ggpubr::color_palette(c(col12,col8,col4,col6,col10,col13,col11,col7,col3,col9,col2,col1))+
  theme(legend.position="none",
        axis.title=element_text(size=13,face="plain",color="black"),
        axis.text = element_text(size=10,face="plain",color="black"),
        legend.title=element_text(size=14,face="plain",color="black")
  )



###########Get enterotypes######################
mothur > get.communitytype(shared=genus_abund.shared, method=pam, label=0.03)


###########Enterotypes#####################################################################################################################3

install.packages("clusterSim")
install.packages("flexclust")
install.packages("fpc")
library(cluster)
library(clusterSim)
library(ade4)
library(vegan)
library(flexclust)
library(fpc)

###read data
setwd("C:/Users/Fuyu Shi/Desktop/bar/enterope")
data=read.table("all.txt", header=T, row.names=1, dec=".", sep="\t")
data
#a probability distribution distance metric related to Jensen-Shannon divergence (JSD) to cluster the samples.
#Here is an example complete function to create JSD distance matrix in R:
dist.JSD <- function(inMatrix, pseudocount=0.000001, ...) {
  KLD <- function(x,y) sum(x *log(x/y))
  JSD<- function(x,y) sqrt(0.5 * KLD(x, (x+y)/2) + 0.5 * KLD(y, (x+y)/2))
  matrixColSize <- length(colnames(inMatrix))
  matrixRowSize <- length(rownames(inMatrix))
  colnames <- colnames(inMatrix)
  resultsMatrix <- matrix(0, matrixColSize, matrixColSize)
  
  inMatrix = apply(inMatrix,1:2,function(x) ifelse (x==0,pseudocount,x))
  
  for(i in 1:matrixColSize) {
    for(j in 1:matrixColSize) { 
      resultsMatrix[i,j]=JSD(as.vector(inMatrix[,i]),
                             as.vector(inMatrix[,j]))
    }
  }
  colnames -> colnames(resultsMatrix) -> rownames(resultsMatrix)
  as.dist(resultsMatrix)->resultsMatrix
  attr(resultsMatrix, "method") <- "dist"
  return(resultsMatrix) 
}
#we can apply this function on our data
data.dist=dist.JSD(data)

###calculate the PS based on PAM cluster using code from Dr.Knights.
#!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!Import the code, relicate five runs:
PS1=prediction.strength(data.dist)
PS1
PS2=prediction.strength(data.dist)
PS2
PS3=prediction.strength(data.dist)
PS3
PS4=prediction.strength(data.dist)
PS4
PS5=prediction.strength(data.dist)
PS5

PS <- (PS1+PS2+PS3+PS4+PS5)/5  ###Artifical
PS
#We can get average PS index for supporting cluster division.

1.2. ##calculate the rJSD distance.
data.dist=sqrt(data.dist)####data.dist was generated from the above code.
#!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!Import the code, relicate five runs:
PS1=prediction.strength(data.dist)
PS1
PS2=prediction.strength(data.dist)
PS2
PS3=prediction.strength(data.dist)
PS3
PS4=prediction.strength(data.dist)
PS4
PS5=prediction.strength(data.dist)
PS5

PS <- (PS1+PS2+PS3+PS4+PS5)/5###Artifical
PS

#We can get average PS index for supporting cluster division.
1.3. ###calculate the Bray-Curtis distance(BC)Using the "Vegan" package and then calculate the PS using the code of Dr.Knights.
data.transfer<-t(data) ###transform the rows and column
data.dist<-vegdist(data.transfer, method="bray", binary=FALSE)
data.dist
#!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!Import the code, relicate five runs:
PS1=prediction.strength(data.dist)
PS1
PS2=prediction.strength(data.dist)
PS2
PS3=prediction.strength(data.dist)
PS3
PS4=prediction.strength(data.dist)
PS4
PS5=prediction.strength(data.dist)
PS5

PS <- (PS1+PS2+PS3+PS4+PS5)/5###Artifical
PS



2. ###calculating the Calinski-Harabasz (CH) Index based on the "clusterSim" pakage.  Large sample size!!!!!
pam(as.dist(x), k, diss=TRUE) # x is a distance matrix and k the number of clusters
pam.clustering=function(x,k) { # x is a distance matrix and k the number of clusters
  require(cluster)
  cluster = as.vector(pam(as.dist(x), k, diss=TRUE)$clustering)
  return(cluster)
}
nclusters=NULL  #### if we use the BC,rJSD and Euclidean distance, do not use t(data), just use data.transfer.

for (k in 1:20) { 
  if (k==1) {
    nclusters[k]=NA 
  } else {
    data.cluster_temp=pam.clustering(data.dist, k)
    nclusters[k]=index.G1(t(data),data.cluster_temp,  d = data.dist,
                          centrotypes = "medoids")
  }
}

### evaluating the cluster number using CH index.
plot(nclusters, type="h", xlab="k clusters", ylab="CH index")### evaluating the cluster number using CH index.
###determining the cluster number
data.cluster=pam.clustering(data.dist, k=3)
data.cluster
3. ##calculating the aveage silhouette index (SI)based on the "cluster" package
obs.silhouette=mean(silhouette(data.cluster, data.dist)[,3])
obs.silhouette


###Based on the PS result, we determined the best nurmber of cluster is k=3 using JSD.
data.dist=dist.JSD(data)

data.cluster=pam.clustering(data.dist, k=3)
data.cluster
4. ###plot the cluster result based on the JDS(JDS的PS值最高).
data.dist=dist.JSD(data)

data.cluster=pam.clustering(data.dist, k=3)
data.cluster
#Principal coordinates analysis (PCoA)
obs.pcoa=dudi.pco(data.dist, scannf=F, nf=3)
col1 = rgb(250/255,60/255,60/255)
col2 = rgb(0/255,220/255,0/255)
col3 = rgb(30/255,60/255,255/255)
col4 = rgb(0/255,200/255,200/255)
col5 = rgb(240/255,0/255,130/255)
col6 = rgb(230/255,220/255,50/255)
col7 = rgb(240/255,130/255,40/255)
col8 = rgb(160/255,0/255,200/255)
col9 = rgb(160/255,230/255,50/255)
col10 = rgb(0/255,160/255,255/255)
col11 = rgb(230/255,175/255,45/255)
col12 = rgb(0/255,210/255,140/255)
col13 = rgb(247/255,153/255,209/255)

color <- c(col1,col3,col7)

s.class(obs.pcoa$li, fac=as.factor(data.cluster), cellipse = 1.5,grid=F,col=c(2,4))  ###obs.pcoa$li represent the dataframe dfxy.
s.class(obs.pcoa$li, fac=as.factor(data.cluster), cellipse = 1.5,grid=F,col=c(1,8))
s.class(obs.pcoa$li, fac=as.factor(data.cluster), cellipse = 1.5,grid=F,col=palette(rainbow(10)))
s.class(obs.pcoa$li, fac=as.factor(data.cluster), cellipse = 1.5,grid=F,col=color)

plot(s.class, fac=as.factor(data.cluster))
labs <- rownames(obs.pcoa$li)
text(obs.pcoa$li,labels=labs,adj=c(-.1,-.8),cex=0.6,col=3)
text(obs.pcoa$li,labels=labs,adj=c(-.1,-.8),cex=0.6,col="green")
text(obs.pcoa$li,labels=labs,adj=c(-.1,-.8),cex=0.6,col="#8B6914")
text(obs.pcoa$li,labels=labs,adj=c(-.1,-.8),cex=0.6,col=1:8)
text(obs.pcoa$li,labels=labs,adj=c(-.1,-.8),cex=0.6,col=1:16)
text(obs.pcoa$li,labels=labs,adj=c(-.1,-.8),cex=0.6,col=palette(rainbow(10)))
#Anosim analysis
data.group=read.table("simper_JSD_group.txt", header=T, row.names=1, dec=".", sep="\t")

anosim_location = anosim(data.dist, data.group$JSD)
anosim_location # take a look at results
anosim_location$statistic
anosim_location$signif
cdis=anosim_location$dis.rank[as.vector(anosim_location$class.vec)=="1"]
fdis=anosim_location$dis.rank[as.vector(anosim_location$class.vec)=="2"]
adis=anosim_location$dis.rank[as.vector(anosim_location$class.vec)=="3"]

bedis=anosim_location$dis.rank[as.vector(anosim_location$class.vec)=="Between"]

par(bty='l')
boxplot(bedis,cdis,fdis,adis,
        xaxt='n',ylab='Distance rank',col=c(col4,col1,col3,col7),ylim=c(0,50000),
        width=c(0.2,0.2,0.2,0.2),border=c('turquoise4','red4','navyblue','orange4'))
axis(1,at=c(1,2,3,4),label=c('Between','P1','P2','P3'))
text(3,48000,paste('p value', anosim_location$signif,sep=' = ') ,cex=1.2)
text(2,48000,paste('R ',anosim_location$statistic ,sep=' = ') ,cex=1.2)
data=t(data)  ###### row with the variables (aniaml name), and the column with the taxa name.
data.group=read.table("simper_JSD_group.txt", header=T, row.names=1, dec=".", sep="\t")
data.group
##### this file define the group for the samples, which could be obtained from the "data.cluster" using "as.factor" fuction, like "data.factor=as.factor(data.cluster)". 
sim <- with(data.group, simper(data,permutations = 0, group=c("1","2","3")))
summary(sim,ordered = TRUE) ###ordered "the species be ordered by their average contribution".



#######################################BC DISSIMILARITY#############################################################33

###Based on the PS result, we determined the best nurmber of cluster is k=3 using JSD.
data.transfer<-t(data) ###transform the rows and column
data.dist<-vegdist(data.transfer, method="bray", binary=FALSE)
data.dist

data.cluster=pam.clustering(data.dist, k=3)
data.cluster
4. ###plot the cluster result based on the BC
#Principal coordinates analysis (PCoA)
obs.pcoa=dudi.pco(data.dist, scannf=F, nf=3)
col1 = rgb(250/255,60/255,60/255)
col2 = rgb(0/255,220/255,0/255)
col3 = rgb(30/255,60/255,255/255)
col4 = rgb(0/255,200/255,200/255)
col5 = rgb(240/255,0/255,130/255)
col6 = rgb(230/255,220/255,50/255)
col7 = rgb(240/255,130/255,40/255)
col8 = rgb(160/255,0/255,200/255)
col9 = rgb(160/255,230/255,50/255)
col10 = rgb(0/255,160/255,255/255)
col11 = rgb(230/255,175/255,45/255)
col12 = rgb(0/255,210/255,140/255)
col13 = rgb(247/255,153/255,209/255)

color <- c(col1,col3,col7)

s.class(obs.pcoa$li, fac=as.factor(data.cluster), cellipse = 1.5,grid=F,col=c(2,4))  ###obs.pcoa$li represent the dataframe dfxy.
s.class(obs.pcoa$li, fac=as.factor(data.cluster), cellipse = 1.5,grid=F,col=c(1,8))
s.class(obs.pcoa$li, fac=as.factor(data.cluster), cellipse = 1.5,grid=F,col=palette(rainbow(10)))
s.class(obs.pcoa$li, fac=as.factor(data.cluster), cellipse = 1.5,grid=F,col=color)

plot(s.class, fac=as.factor(data.cluster))
labs <- rownames(obs.pcoa$li)
text(obs.pcoa$li,labels=labs,adj=c(-.1,-.8),cex=0.6,col=3)
text(obs.pcoa$li,labels=labs,adj=c(-.1,-.8),cex=0.6,col="green")
text(obs.pcoa$li,labels=labs,adj=c(-.1,-.8),cex=0.6,col="#8B6914")
text(obs.pcoa$li,labels=labs,adj=c(-.1,-.8),cex=0.6,col=1:8)
text(obs.pcoa$li,labels=labs,adj=c(-.1,-.8),cex=0.6,col=1:16)
text(obs.pcoa$li,labels=labs,adj=c(-.1,-.8),cex=0.6,col=palette(rainbow(10)))
###identifying taxa contributing to groups based on BC distance, the SIMPER method in "vegan" package was used.

data=t(data)  ###### row with the variables (aniaml name), and the column with the taxa name.
data.group=read.table("simper_BC_group.txt", header=T, row.names=1, dec=".", sep="\t")
data.group
##### this file define the group for the samples, which could be obtained from the "data.cluster" using "as.factor" fuction, like "data.factor=as.factor(data.cluster)". 
sim <- with(data.group, simper(data,permutations = 0, group=c("1","2","3")))
summary(sim,ordered = TRUE) ###ordered "the species be ordered by their average contribution".







#Anosim analysis
data.group=read.table("simper_BC_group.txt", header=T, row.names=1, dec=".", sep="\t")

anosim_location = anosim(data.dist, data.group$entrotype)
anosim_location # take a look at results
anosim_location$statistic
anosim_location$signif
cdis=anosim_location$dis.rank[as.vector(anosim_location$class.vec)=="1"]
fdis=anosim_location$dis.rank[as.vector(anosim_location$class.vec)=="2"]
adis=anosim_location$dis.rank[as.vector(anosim_location$class.vec)=="3"]

bedis=anosim_location$dis.rank[as.vector(anosim_location$class.vec)=="Between"]

par(bty='l')
boxplot(bedis,cdis,fdis,adis,
        xaxt='n',ylab='Distance rank',col=c(col4,col1,col3,col7),ylim=c(0,50000),
        width=c(0.2,0.2,0.2,0.2),border=c('turquoise4','red4','navyblue','orange4'))
axis(1,at=c(1,2,3,4),label=c('Between','P1','P2','P3'))
text(3,48000,paste('p value', anosim_location$signif,sep=' = ') ,cex=1.2)
text(2,48000,paste('R ',anosim_location$statistic ,sep=' = ') ,cex=1.2)


#compared with BC and JSD, we concluded that BC is better,so the BC will be used in the next analysis.


###PCoA analysis for the raw data based on BC distance.

data=t(data)###transform the data format.
PCoA.res<-capscale(data~1,distance="bray")
PCoA.res

######VEGDIST: Dissimilarity index, partial match to "manhattan", "euclidean", "canberra", "bray", "kulczynski", "jaccard", "gower", "altGower", "morisita", "horn", "mountford", "raup" , "binomial", "chao", "cao" or "mahalanobis".
######DIST: the distance measure to be used. This must be one of "euclidean", "maximum", "manhattan", "canberra", "binary" or "minkowski". Any unambiguous substring can be given.

summary(PCoA.res) 


###kernel density estimation(kde) using the "ks" package, kde is a popular tool for visualising the distribution of data.
???
  
  # Kernel Density Plot
  data.kes<-kde(x=data,positive=TRUE)

###identifying taxa contributing to groups based on BC distance, the SIMPER method in "vegan" package was used.

data=t(data)  ###### row with the variables (aniaml name), and the column with the taxa name.
data.group=read.table("simper1.group.txt", header=T, row.names=1, dec=".", sep="\t")
data.group
##### this file define the group for the samples, which could be obtained from the "data.cluster" using "as.factor" fuction, like "data.factor=as.factor(data.cluster)". 
sim <- with(data.group, simper(data,permutations = 0, group=c("P1","P2","P3")))
summary(sim,ordered = TRUE) ###ordered "the species be ordered by their average contribution".










#######################################Fisher-test

Genus <-
  matrix(c(15,3,3,15),
         nrow = 2,
         dimnames =
           list(c("P1", "P2"),
                c("Overrepresented", "Not Overrepresented")))
fisher.test(Genus, alternative = "two.sided", conf.level = 0.99, simulate.p.value = FALSE, B = 2000)
p=fisher.test(Genus, alternative = "two.sided", conf.level = 0.99, simulate.p.value = FALSE, B = 10000)[1]
p.adjust(p, method = "fdr",n=length(p))




################################################
###read data
setwd("C:/Users/Fuyu Shi/Desktop/bar/enterope/BC")
library(ggplot2)
data=read.table("BC_grass_frequency_season.txt", header=T, row.names=1, dec=".", sep="\t")
col1 = rgb(250/255,60/255,60/255)
col2 = rgb(0/255,220/255,0/255)
col3 = rgb(30/255,60/255,255/255)
col4 = rgb(0/255,200/255,200/255)
col5 = rgb(240/255,0/255,130/255)
col6 = rgb(230/255,220/255,50/255)
col7 = rgb(240/255,130/255,40/255)
col8 = rgb(160/255,0/255,200/255)
col9 = rgb(160/255,230/255,50/255)
col10 = rgb(0/255,160/255,255/255)
col11 = rgb(230/255,175/255,45/255)
col12 = rgb(0/255,210/255,140/255)
col13 = rgb(247/255,153/255,209/255)

color <- c(col1,col7,col3)

data$season <- factor(data$season,levels=c("spring","summer","autumn","winter"))



#	Use	position	=	position_dodge()
p	<-	ggplot(data,	aes(x	=	season,	y	=	value))	+	geom_bar(			
  aes(color	=	entrotype,	fill	=	entrotype),	
  stat	=	"identity",	position	=	position_dodge(0.8),				
  width	=	0.7	)	+	
  coord_cartesian(ylim=c(0,100)) + 
  scale_color_manual(values	=	c(col1,col3,col7))+
  scale_fill_manual(values	=	c(col1,col3,col7)) +
  theme_classic()+
  theme(axis.text.x = element_text(size=12),  
        axis.text.y = element_text(size=12), 
        axis.title.x = element_text(size=2), 
        axis.title.y = element_text(size=12),
        legend.title = element_text(size=12),
        legend.text = element_text(size=10)) 
p


#NMDS
library(ggplot2)
library(vegan)
otus = read.csv(file = "C:/Users/Fuyu Shi/Desktop/bar/NMDS/grass.csv", header = TRUE, check.names = FALSE, row.names = 1)
metadata = read.csv(file = "C:/Users/Fuyu Shi/Desktop/bar/NMDS/EPIPHYTE_METADATA1.csv", header = TRUE, check.names = FALSE, row.names = 1)
good_samples <- colnames(otus[(colSums(decostand(otus,"pa")) >= 1)])     # decostand(x,"pa") counts presence/absence
otus = otus[,good_samples]
metadata = metadata[good_samples,]
t_otus <- as.data.frame(t(otus))
min_depth = min(colSums(otus))
t_otus_rarefied <- as.data.frame(round(rrarefy(t_otus, min_depth)))
sqrt_t_otus_rarefied = sqrt(t_otus_rarefied)
rank.totus <- rankindex(as.matrix(sqrt_t_otus_rarefied), t_otus_rarefied, indices = c("bray", "euclid", "manhattan", "horn"), method = "spearman")
print(paste("The highest rank was given by the", names(sort(rank.totus, decreasing = TRUE)[1]), "method."))
otus_dist = as.matrix((vegdist(t_otus_rarefied, "bray")))
write.table(otus_dist, file="bray dissimilarity.biom", append = F, sep="\t", quote=F, row.names=T, col.names=T)
#perform NMDS
NMDS = metaMDS(otus_dist)
#build a data frame with NMDS coordinates and metadata
MDS1 = NMDS$points[,1]
MDS2 = NMDS$points[,2]
NMDS = data.frame(MDS1 = MDS1, MDS2 = MDS2, Season = metadata$Season)
NMDS$Season <- factor(NMDS$Season,levels=c("Spring","Summer","Autumn","Winter"))
col1 = rgb(250/255,60/255,60/255)
col2 = rgb(0/255,220/255,0/255)
col3 = rgb(30/255,60/255,255/255)
col4 = rgb(0/255,200/255,200/255)
col5 = rgb(240/255,0/255,130/255)
col6 = rgb(230/255,220/255,50/255)
col7 = rgb(240/255,130/255,40/255)
col8 = rgb(160/255,0/255,200/255)
col9 = rgb(160/255,230/255,50/255)
col10 = rgb(0/255,160/255,255/255)
col11 = rgb(230/255,175/255,45/255)
col12 = rgb(0/255,210/255,140/255)
col13 = rgb(247/255,153/255,209/255)

col14 = rgb(109/255,227/255,255/255)
col16 = rgb(175/255,240/255,255/255)
col15 = rgb(153/255,153/255,153/255)



cols <- c(col7, col1,col8,col13)
head(NMDS)
p1=ggplot(NMDS, aes(x=MDS1, y=MDS2, col=NMDS$Season)) +
  geom_point(data=metadata,size=6,shape=17,alpha=0.8) +
  stat_ellipse(type = "norm", linetype = 2)+
  theme_bw() +
  scale_color_manual(values=cols)+
  guides(colour=guide_legend(override.aes = list(shape = 17)))+
  labs(title = "Trans-humance management",x="NMDS1",y="NMDS2",size=14)+
  theme(axis.text.x = element_text(color="black", size=12), axis.text.y = element_text(color="black", size=12),
        axis.title.x=element_text(size=14),axis.title.y=element_text(size=14),legend.text=element_text(lineheight=.8,size=13), legend.title = element_text(size = 13))+
  theme(plot.title = element_text(size = 12, face = "bold") , legend.title=element_text(size=12) ,legend.text=element_text(size=10))
p1

#Anosim analysis
anosim_location = anosim(otus_dist, metadata$Season,permutations = 9999)
anosim_location # take a look at results
summary(anosim_location)
plot(anosim_location)

adonis_location = adonis(otus_dist ~ Season, metadata,permutations = 9999)
adonis_location # take a look at results; there are no summary() or plot() methods included
distance_data<-vegdist(otus_dist)
anova(betadisper(distance_data,metadata$Season))



#Procrustes analysis
library("vegan")
library("ggplot2")
library("cowplot")
#set working environment
setwd("C:/Users/Fuyu Shi/Desktop/bar/man/procrustes_analysis")
getwd()
#bray-curtis similarity of diet and microbiome, Mantel test 
metadata = read.csv(file = "C:/Users/Fuyu Shi/Desktop/bar/man/EPIPHYTE_METADATA1.csv", header = TRUE, check.names = FALSE, row.names = 1)

df1 = read.csv(file = "C:/Users/Fuyu Shi/Desktop/bar/man/procrustes_analysis/grass_diet1.csv", header= TRUE,check.names = FALSE, row.names = 1)

df2 = read.csv(file = "C:/Users/Fuyu Shi/Desktop/bar/man/procrustes_analysis/grass_microbiome1.csv", header= TRUE,check.names = FALSE, row.names = 1)

#abundance data frame - bray curtis dissimilarity
dist.abund <- vegdist(df1, method = "bray")
dist.abund <- as.dist(dist.abund)
mdist.abund = vegdist(df2, method = "bray")
mdist.abund <- as.dist(mdist.abund)
#make pcoas
dpcoa <- as.data.frame(cmdscale(dist.abund)) 

mpcoa <- as.data.frame(cmdscale(mdist.abund))

#procrustes analysis
pro <- procrustes(X = dpcoa, Y = mpcoa, scale = TRUE,symmetric = TRUE)

pro_test <- protest(dpcoa,mpcoa,perm=9999)

eigen <- sqrt(pro$svd$d)
percent_var <- signif(eigen/sum(eigen), 4)*100

beta_pro <- data.frame(pro$X)
trans_pro <- data.frame(pro$Yrot)
beta_pro$UserName <- rownames(beta_pro)
beta_pro$type <- "Diet(Bray_curtis)"

seasons=metadata[,3]

beta_pro=cbind(beta_pro,seasons)

trans_pro$UserName <- rownames(trans_pro)
trans_pro$type <- "Microbiome"
seasons=metadata[,3]

trans_pro=cbind(trans_pro,seasons)
colnames(trans_pro) <- colnames(beta_pro)
pval <- signif(pro_test$signif, 1)
plot <- rbind(beta_pro, trans_pro)
col1 = rgb(250/255,60/255,60/255)
col4 = rgb(0/255,200/255,200/255)
col8 = rgb(160/255,0/255,200/255)
col10 = rgb(0/255,160/255,255/255)


grass_food_micro <- ggplot(plot) +
  geom_point(size = 4, alpha=0.75, aes(x = V1, y = V2, color = seasons,shape=type))+ 
  scale_color_manual(values = c(col8,col1,col10,col4)) +
  theme_classic() +
  scale_x_continuous(limits = c(-0.13,0.13))+
  scale_y_continuous(limits = c(-0.13,0.1))+
  geom_line(aes(x= V1, y=V2, group=UserName), col = "darkgrey", alpha = 0.6,size=0.2) +
  theme(panel.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(size=10,colour="black"),
        legend.position = 'bottom',
        axis.text = element_text(size=10,colour="black"),
        axis.title = element_text(size=13,colour="black"),
        aspect.ratio = 1) +
  guides(color = guide_legend(ncol = 1)) +
  annotate("text", x = 0.07, y = -0.13, label = paste0("p-value=",pval), size = 4) +
  xlab(paste0("PC 1 [",percent_var[1],"%]")) +
  ylab(paste0("PC 2 [",percent_var[2],"%]")) 

grass_food_micro_leg <- get_legend(grass_food_micro) 

grass_food_micro + theme(legend.position = "right")


