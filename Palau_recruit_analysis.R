##Analysis of recruit and adult communities, Palau 2021-2023
#By Kirstin Meyer-Kaiser, May 2025

library(vegan)
library(ggplot2)
library(pairwiseAdonis)
library(ggpubr)
library(RColorBrewer)
library(pals)
library(dplyr)
library(lubridate)
library(car)
library(tidyverse)
library(iNEXT)

#Load in data files
apath<-file.choose() #Data_biodiv
Biodiv<-read.csv(apath)
Factors.biodiv<-Biodiv[,1:5]
Species.biodiv<-Biodiv[,6:53]
Species.biodiv<-subset(Species.biodiv,select=-c(Cycloseris,Cynarina,Parascolymia,Stylaraea,Trachyphyllia))

bpath<-file.choose() #Data_transects
Transects<-read.csv(bpath)
Factors.transects<-Transects[,1:6]
Species.transects<-Transects[,7:46]
Species.transects<-subset(Species.transects,select=-c(Cycloseris,Cynarina,Parascolymia,Stylaraea,Trachyphyllia))

#########################################################################
##Rarefaction curves - transects
Species.transects.sum<-aggregate(Species.transects,by=list(Factors.transects$Abbrev),FUN=sum)
Species.transects.sum<-Species.transects.sum[,2:36]
rowSums(Species.transects.sum)

#Calculate rarefaction 
rarefact=matrix(,nrow=39,ncol=14)
i=1
d<-c(1,2,3,4,5,6,7,8,9,10,20,40,60,80,100,120,137,159,173,180,193,221,241,261,264,266,294,299,332,360,400,450,500,543,600,700,800,900,961)
for (x in d)
{
  rarefact[i,]<-rarefy(Species.transects.sum,x)
  i=i+1
}
Rarefa_data<-data.frame(d,rarefact)
colnames(Rarefa_data)<-c("Indv","Airai_adult","Airai_juv","Nger_adult","Nger_juv","Mech_adult","Mech_juv","Outer_adult","Outer_juv","Risong_adult","Risong_juv","Taoch_adult","Taoch_juv","Ngel_adult","Ngel_juv")

#Format data for plotting - adults
A.ad.ra<-data.frame(d[1:27],Rarefa_data$Airai_adult[1:27])
colnames(A.ad.ra)<-c("Indv","Airai_adult")
M.ad.ra<-data.frame(d[1:29],Rarefa_data$Mech_adult[1:29])
colnames(M.ad.ra)<-c("Indv","Mech_adult")
X.ad.ra<-data.frame(d[1:22],Rarefa_data$Ngel_adult[1:22])
colnames(X.ad.ra)<-c("Indv","Ngel_adult")
N.ad.ra<-data.frame(d[1:21],Rarefa_data$Nger_adult[1:21])
colnames(N.ad.ra)<-c("Indv","Nger_adult")
O.ad.ra<-data.frame(d[1:25],Rarefa_data$Outer_adult[1:25])
colnames(O.ad.ra)<-c("Indv","Outer_adult")
R.ad.ra<-data.frame(d[1:34],Rarefa_data$Risong_adult[1:34])
colnames(R.ad.ra)<-c("Indv","Risong_adult")
T.ad.ra<-data.frame(d[1:39],Rarefa_data$Taoch_adult[1:39])
colnames(T.ad.ra)<-c("Indv","Taoch_adult")

#Rarefaction figure - adults
RareadultT<-ggplot()+
  geom_line(data=A.ad.ra,aes(x=Indv,y=Airai_adult,colour="Airai"),linewidth=2)+
  geom_line(data=M.ad.ra,aes(x=Indv,y=Mech_adult,colour="Mecherchar"),linewidth=2)+
  geom_line(data=X.ad.ra,aes(x=Indv,y=Ngel_adult,colour="Ngelsibel"),linewidth=2)+
  geom_line(data=N.ad.ra,aes(x=Indv,y=Nger_adult,colour="Ngerur"),linewidth=2)+
  geom_line(data=O.ad.ra,aes(x=Indv,y=Outer_adult,colour="Outer Taoch"),linewidth=2)+
  geom_line(data=R.ad.ra,aes(x=Indv,y=Risong_adult,colour="Risong"),linewidth=2)+
  geom_line(data=T.ad.ra,aes(x=Indv,y=Taoch_adult,colour="Taoch"),linewidth=2)+
  theme_classic()+xlab("No. individuals")+ylab("Rarefied generic richness")+ylim(0,20)+
  scale_color_manual(values=c("Airai"="skyblue","Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"))+
  guides(color=guide_legend("Site"))+
  theme(legend.text=element_text(size=12),legend.title=element_text(size=14))+
  theme(axis.text.x=element_text(size=12),axis.title.x=element_text(size=14))+
  theme(axis.text.y=element_text(size=12),axis.title.y=element_text(size=14))
RareadultT

#Format data for plotting - juveniles
A.ju.ra<-data.frame(d[1:24],Rarefa_data$Airai_juv[1:24])
colnames(A.ju.ra)<-c("Indv","Airai_juv")
M.ju.ra<-data.frame(d[1:23],Rarefa_data$Mech_juv[1:23])
colnames(M.ju.ra)<-c("Indv","Mech_juv")
X.ju.ra<-data.frame(d[1:28],Rarefa_data$Ngel_juv[1:28])
colnames(X.ju.ra)<-c("Indv","Ngel_juv")
N.ju.ra<-data.frame(d[1:18],Rarefa_data$Nger_juv[1:18])
colnames(N.ju.ra)<-c("Indv","Nger_juv")
O.ju.ra<-data.frame(d[1:17],Rarefa_data$Outer_juv[1:17])
colnames(O.ju.ra)<-c("Indv","Outer_juv")
R.ju.ra<-data.frame(d[1:20],Rarefa_data$Risong_juv[1:20])
colnames(R.ju.ra)<-c("Indv","Risong_juv")
T.ju.ra<-data.frame(d[1:19],Rarefa_data$Taoch_juv[1:19])
colnames(T.ju.ra)<-c("Indv","Taoch_juv")

#Species accumulation figure - juveniles
RarejuveT<-ggplot()+
  geom_line(data=A.ju.ra,aes(x=Indv,y=Airai_juv,colour="Airai"),linewidth=2)+
  geom_line(data=M.ju.ra,aes(x=Indv,y=Mech_juv,colour="Mecherchar"),linewidth=2)+
  geom_line(data=X.ju.ra,aes(x=Indv,y=Ngel_juv,colour="Ngelsibel"),linewidth=2)+
  geom_line(data=N.ju.ra,aes(x=Indv,y=Nger_juv,colour="Ngerur"),linewidth=2)+
  geom_line(data=O.ju.ra,aes(x=Indv,y=Outer_juv,colour="Outer Taoch"),linewidth=2)+
  geom_line(data=R.ju.ra,aes(x=Indv,y=Risong_juv,colour="Risong"),linewidth=2)+
  geom_line(data=T.ju.ra,aes(x=Indv,y=Taoch_juv,colour="Taoch"),linewidth=2)+
  theme_classic()+xlab("No. individuals")+ylab("Rarefied generic richness")+ylim(0,20)+
  scale_color_manual(values=c("Airai"="skyblue","Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"))+
  guides(color=guide_legend("Site"))+
  theme(legend.text=element_text(size=12),legend.title=element_text(size=14))+
  theme(axis.text.x=element_text(size=12),axis.title.x=element_text(size=14))+
  theme(axis.text.y=element_text(size=12),axis.title.y=element_text(size=14))
RarejuveT

#Combine rarefaction figures
Rarefactfig<-ggarrange(RarejuveT,RareadultT+rremove("ylab"),ncol=2,nrow=1,common.legend=T,legend="right",labels=c("A - juveniles","B - adults"))
Rarefactfig
#Saving Image
ggsave("Fig5_Gencaccum.png", width = 12, height = 4, units=c("in"), bg="White",dpi=300)

#Redo rarefaction curves with extrapolation 
#Adults
Species.transects.sum<-aggregate(Species.transects,by=list(Factors.transects$Site,Factors.transects$Stage),FUN=sum)
Transectadult<-Species.transects.sum[Species.transects.sum$Group.2=="Adult",]
row.names(Transectadult)<-Transectadult$Group.1
Transectadult<-Transectadult[,-c(1:2)]
Transectadult.iNEXT<-t(Transectadult)
iNEXTadults<-iNEXT(Transectadult.iNEXT,q=0,datatype="abundance",endpoint=1000)
iNEXTadultfig<-ggiNEXT(iNEXTadults,type=1,facet.var="None",se=FALSE)+
  theme_classic()+xlab("No. individuals")+ylab("Rarefied generic richness")+ylim(0,20)+
  scale_color_manual(values=c("Airai"="skyblue","Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"))+
  scale_shape_manual(values=c("Airai"=20,"Risong"=20,"Ngerur"=20,"Taoch"=20,"Outer Taoch"=20,"Mecherchar"=20,"Ngelsibel"=20))+
  guides(color=guide_legend("Site"),shape="none")+
  theme(legend.text=element_text(size=12),legend.title=element_text(size=14))+
  theme(axis.text.x=element_text(size=12),axis.title.x=element_text(size=14))+
  theme(axis.text.y=element_text(size=12),axis.title.y=element_text(size=14))
iNEXTadultfig

#Juveniles
Species.transects.sum<-aggregate(Species.transects,by=list(Factors.transects$Site,Factors.transects$Stage),FUN=sum)
Transectjuve<-Species.transects.sum[Species.transects.sum$Group.2=="Juvenile",]
row.names(Transectjuve)<-Transectjuve$Group.1
Transectjuve<-Transectjuve[,-c(1:2)]
Transectjuve.iNEXT<-t(Transectjuve)
iNEXTjuve<-iNEXT(Transectjuve.iNEXT,q=0,datatype="abundance",endpoint=1000)
iNEXTjuvefig<-ggiNEXT(iNEXTjuve,type=1,facet.var="None",se=FALSE)+
  theme_classic()+xlab("No. individuals")+ylab("Rarefied generic richness")+xlim(0,300)+ylim(0,20)+
  scale_color_manual(values=c("Airai"="skyblue","Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"))+
  scale_shape_manual(values=c("Airai"=20,"Risong"=20,"Ngerur"=20,"Taoch"=20,"Outer Taoch"=20,"Mecherchar"=20,"Ngelsibel"=20))+
  guides(color=guide_legend("Site"),shape="none")+
  theme(legend.text=element_text(size=12),legend.title=element_text(size=14))+
  theme(axis.text.x=element_text(size=12),axis.title.x=element_text(size=14))+
  theme(axis.text.y=element_text(size=12),axis.title.y=element_text(size=14))
iNEXTjuvefig

#Combine extrapolated rarefaction figures
Rarefactfig<-ggarrange(iNEXTjuvefig,iNEXTadultfig+rremove("ylab"),ncol=2,nrow=1,common.legend=T,legend="right",labels=c("A - juveniles","B - adults"))
Rarefactfig
#Saving Image
ggsave("Fig5_Gencaccum_extrap.png",width=12,height=4,units=c("in"),bg="White",dpi=300)

#############################################################################
#Alpha diversity - species richness - biodiversity survey

#Calculate species richness
Biodiv.S=data.frame(matrix(,nrow=14,ncol=1))
for (j in 1:14) {Biodiv.S[j,1]<-sum(Species.biodiv[j,1:43]>0, na.rm=TRUE)} 
colnames(Biodiv.S)<-c("S")
Biodiv.S<-as.numeric(Biodiv.S$S)
BB<-data.frame(Biodiv.S)

#Format data for plotting
Biodiv.SS<-data.frame(cbind(BB,Factors.biodiv$Site,Factors.biodiv$Type,Factors.biodiv$Stage,Factors.biodiv$Abbrev))
colnames(Biodiv.SS)<-c("S","Site","Type","Stage","Abbrev")

##Graph species richness - bar chart with estimate points
AdultEst<-iNEXTadults$iNextEst$size_based[iNEXTadults$iNextEst$size_based$m==1000,]
AdultEst$Stage<-c("Adult")
JuveEst<-iNEXTjuve$iNextEst$size_based[iNEXTjuve$iNextEst$size_based$m==1000,]
JuveEst$Stage<-c("Juvenile")
AllEst<-rbind(AdultEst,JuveEst)
AllEst<-AllEst%>%rename(Site=Assemblage)

Biodiv.S.plot2<-ggplot(data=Biodiv.SS)+
  geom_col(aes(x=Site,y=S,fill=Site,alpha=Stage),position="dodge")+
  geom_point(data=AllEst,aes(x=Site,y=qD,fill=Site,shape=Stage,alpha=Stage),color="black",position=position_dodge(width=0.9),size=3)+
  geom_errorbar(data=AllEst,aes(group=Stage,x=Site,ymax=qD.UCL,ymin=qD.LCL,alpha=Stage),color="black",position=position_dodge(width=0.9),width=0.2)+
  theme_classic()+xlab("Site")+ylab("Generic richness")+
  scale_fill_manual(values=c("Airai"="skyblue","Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"))+
  scale_shape_manual(values=c("Adult"=22,"Juvenile"=21))+
  scale_x_discrete(limits=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"),guide=guide_axis(n.dodge=2))+
  scale_alpha_manual(values=c("Adult"=1.0,"Juvenile"=0.5))+
  guides(fill=guide_legend("Site",override.aes=list(shape = NA)),shape=guide_legend("Stage"))
Biodiv.S.plot2

ggsave("Fig6_GenRich_biodiv.png",width=6,height=3.5,units=c("in"),bg="White",dpi=300)

#Species richness - transects

#Calculate species richness - rarefied
rowSums(Species.transects)
Transect.S.rare<-as.data.frame(rarefy(Species.transects,20))
colnames(Transect.S.rare)<-c("ES20")
Transect.S.rare2<-data.frame(cbind(Transect.S.rare,Factors.transects$Site,Factors.transects$Type,Factors.transects$Stage,Factors.transects$Abbrev))
colnames(Transect.S.rare2)<-c("ES20","Site","Type","Stage","Abbrev")

##Graph species richness - rarefied
Transect.S.rareplot<-ggplot(data=Transect.S.rare2,aes(x=Site,y=ES20,color=Site))+
  geom_boxplot()+geom_jitter(position=position_jitter(0.1),alpha=0.5)+
  theme_classic()+xlab("Site")+ylab("Generic richness")+
  theme_classic()+xlab("Site")+ylab("Rarefied generic richness ES(20)")+
  scale_color_manual(values=c("Airai"="skyblue","Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"))+
  scale_x_discrete(limits=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"),guide=guide_axis(n.dodge=2))+
  guides(colour=guide_legend("Site"))
Transect.S.rareplot

#Calculate species richness
Transect.S=data.frame(matrix(,nrow=82,ncol=1))
for (j in 1:82) {Transect.S[j,1]<-sum(Species.transects[j,1:35]>0,na.rm=TRUE)} 
colnames(Transect.S)<-c("S")
Transect.S<-as.numeric(Transect.S$S)
TT<-data.frame(Transect.S)

#Graph species richness
Transect.SS<-data.frame(cbind(TT,Factors.transects))
colnames(Transect.SS)<-c("S","Site","Type","Location","Stage","Transect","Abbrev")
Transect.SSA<-Transect.SS[Transect.SS$Stage=="Adult",]
Transect.SSJ<-Transect.SS[Transect.SS$Stage=="Juvenile",]

Transect.SA.plot<-ggplot(data=Transect.SSA,aes(x=Site,y=S,colour=Site))+
  geom_boxplot()+geom_jitter(position=position_jitter(0.1),alpha=0.5)+theme_classic()+xlab("Site")+ylab("Number of genera")+
  scale_color_manual(values=c("Airai"="skyblue","Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"))+
  scale_x_discrete(limits=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"),guide=guide_axis(n.dodge=2))+
  ylim(0,15)+guides(colour=guide_legend("Site"))
Transect.SA.plot

Transect.SJ.plot<-ggplot(data=Transect.SSJ,aes(x=Site,y=S,colour=Site))+
  geom_boxplot()+geom_jitter(position=position_jitter(0.1),alpha=0.5)+theme_classic()+xlab("Site")+ylab("Number of genera")+
  scale_color_manual(values=c("Airai"="skyblue","Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"))+
  scale_x_discrete(limits=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"),guide=guide_axis(n.dodge=2))+
  ylim(0,15)+guides(colour=guide_legend("Site"))
Transect.SJ.plot

#Save image
TSplot<-ggarrange(Transect.SJ.plot,Transect.SA.plot+rremove("ylab"),nrow=1,ncol=2,common.legend=T,labels=c("A - juveniles","B - adults"),legend="none")
TSplot
ggsave("Fig8_GenRich_transects.png",width=6,height=3,units=c("in"),bg="White",dpi=300)

###Statistical tests####

#Genus richness between adults and juveniles at each site
shapiro.test(Transect.SS$S)
leveneTest(S~Type,data=Transect.SS)

richav<-aov(S~Type*Stage,data=Transect.SS)
summary(richav)
TukeyHSD(richav)


#############################################################################
##Juvenile abundances - transects

#Calculate abundances
JuveTrans<-Species.transects[Factors.transects$Stage=="Juvenile",]
JuveFact<-Factors.transects[Factors.transects$Stage=="Juvenile",]
JuveN=data.frame(rowSums(JuveTrans))
colnames(JuveN)<-c("N")
Transect.N<-cbind(JuveN,JuveFact)

#Graph juvenile abundance
Transect.N.plot<-ggplot(data=Transect.N,aes(x=Site,y=N,colour=Site))+
  geom_boxplot()+geom_jitter(position=position_jitter(0.1),alpha=0.5)+
  theme_classic()+xlab("Site")+ylab(expression(paste(plain("Juveniles "),"10 m"^plain(-2))))+
  scale_color_manual(values=c("Airai"="skyblue","Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"))+
  scale_x_discrete(limits=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"),guide=guide_axis(n.dodge=2))+
  guides(colour=guide_legend("Site"))
Transect.N.plot

#Save image
ggsave("Fig9_Abund.png",width=6,height=4,units=c("in"),bg="White",dpi=300)

#Abundance - juveniles by location
shapiro.test(Transect.N$N)
juv.aov<-aov(Transect.N$N~Type,data=Transect.N)
summary(juv.aov)

#############################################################################
##Beta diversity 

#nMDS plot - biodiversity 
bnmds<-metaMDS(Species.biodiv,distance="jaccard",autotransform=FALSE)
data.scoresb=as.data.frame(bnmds[["points"]])
data.scoresb$Site=Factors.biodiv$Site
data.scoresb$Stage=Factors.biodiv$Stage
stressb<-bnmds$stress

#Calculate species scores
fit_speciesb<-envfit(bnmds,Species.biodiv,permutations = 999)
species_vectorsb<-as.data.frame(fit_speciesb$vectors$arrows*sqrt(fit_speciesb$vectors$r))
species_vectorsb$species_name<-rownames(species_vectorsb)
simspecb<-c("Porites","Goniastrea","Favites","Dipsastrea","Acropora")
species_vectorsb2<-species_vectorsb[simspecb,]

#Plot with ggplot - biodiversity
Biodiv.nMDS<-ggplot() + 
  geom_point(data=data.scoresb,aes(x=MDS1,y=MDS2,colour=as.factor(Site),shape=as.factor(Stage)),size=2.5,stroke=1) +
  stat_ellipse(data=data.scoresb,aes(x=MDS1,y=MDS2,group=Stage),type="t",alpha=0.2)+
  scale_color_manual(values=c("Airai"="skyblue","Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"))+
  scale_shape_manual(values=c("Adult"=0,"Juvenile"=1),breaks=c("Juvenile","Adult"))+
  theme_bw()+annotate("text",x=Inf,y=Inf,label= paste("Stress =",round(stressb,3)),hjust=1.1,vjust=1.3,size=3)+
  guides(colour=guide_legend("Site"),shape=guide_legend("Stage"))+
  geom_segment(data=species_vectorsb2,aes(x=0,y=0,xend=NMDS1,yend=NMDS2),arrow=arrow(length=unit(0.2,"cm")),color="grey30",alpha = 0.8)+
  geom_text(data=species_vectorsb2,aes(x=NMDS1*1.1,y=NMDS2*1.1,label=species_name),size=3,color="grey30")
Biodiv.nMDS

#nMDS plot - transects
tnmds<-metaMDS(Species.transects,distance="bray",autotransform=FALSE)
data.scorest=as.data.frame(tnmds[["points"]])
data.scorest$Site=Factors.transects$Site
data.scorest$Stage=Factors.transects$Stage
stresst<-tnmds$stress

#Calculate species scores
fit_speciest<-envfit(tnmds,Species.transects,permutations = 999)
species_vectorst<-as.data.frame(fit_speciest$vectors$arrows*sqrt(fit_speciest$vectors$r))
species_vectorst$species_name<-rownames(species_vectorst)
simspec<-c("Porites","Favites","Goniastrea","Fungia","Dipsastraea")
species_vectorst2<-species_vectorst[simspec,]

#Plot with ggplot - transects
Transects.nMDS<-ggplot() + 
  geom_point(data=data.scorest,aes(x=MDS1,y=MDS2,colour=as.factor(Site),shape=as.factor(Stage)),size=2.5,stroke=1) +
  stat_ellipse(data=data.scorest,aes(x=MDS1,y=MDS2,group=Stage),type="t",alpha=0.2)+
  scale_color_manual(values=c("Airai"="skyblue","Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"))+
  scale_shape_manual(values=c("Adult"=0,"Juvenile"=1,"Recruit"=2),breaks=c("Recruit","Juvenile","Adult"))+
  theme_bw()+annotate("text",x=Inf,y=Inf,label= paste("Stress =",round(stresst,3)),hjust=1.1,vjust=1.3,size=3)+
  guides(colour=guide_legend("Site"),shape=guide_legend("Stage"))+
  geom_segment(data=species_vectorst2,aes(x=0,y=0,xend=NMDS1,yend=NMDS2),arrow=arrow(length=unit(0.2,"cm")),color="grey30",alpha = 0.8)+
  geom_text(data=species_vectorst2,aes(x=NMDS1*1.1,y=NMDS2*1.1,label=species_name),size=3,color="grey30")
Transects.nMDS

#Combine figures
nMDSfig<-ggarrange(Transects.nMDS,Biodiv.nMDS,nrow=1,ncol=2,common.legend=T,labels=c("A - transects","B - biodiversity"),vjust=1.7,legend="right")
nMDSfig
#Save image
ggsave("Fig6_nMDS.png",width=10,height=4,units=c("in"),bg="White",dpi=300)

##STATISTICAL TESTS##
#PERMANOVA between life stages - biodiversity
adonis2(Species.biodiv[Factors.biodiv$Stage=="Adult",]~Type,data=Factors.biodiv[Factors.biodiv$Stage=="Adult",],permutations=999,method="jaccard")
adonis2(Species.biodiv[Factors.biodiv$Stage=="Juvenile",]~Type,data=Factors.biodiv[Factors.biodiv$Stage=="Juvenile",],permutations=999,method="jaccard")
adonis2(Species.biodiv[Factors.biodiv$Type=="Outer",]~Stage,data=Factors.biodiv[Factors.biodiv$Type=="Outer",],permutations=999,method="jaccard")
adonis2(Species.biodiv[Factors.biodiv$Type=="Inner",]~Stage,data=Factors.biodiv[Factors.biodiv$Type=="Inner",],permutations=999,method="jaccard")

adonis2(Species.biodiv~Stage,data=Factors.biodiv,strata=Factors.biodiv$Site,permutations=999,method="jaccard")
simper(Species.biodiv,Factors.biodiv$Stage)
simper(Species.biodiv[Factors.biodiv$Stage=="Juvenile",],Factors.biodiv$Type[Factors.biodiv$Stage=="Juvenile",])

#PERMANOVA between life stages - transects
adonis2(Species.transects[Factors.transects$Stage=="Adult",]~Type,data=Factors.transects[Factors.transects$Stage=="Adult",],permutations=999,method="bray")
adonis2(Species.transects[Factors.transects$Stage=="Juvenile",]~Type,data=Factors.transects[Factors.transects$Stage=="Juvenile",],permutations=999,method="bray")
adonis2(Species.transects[Factors.transects$Type=="Outer",]~Stage,data=Factors.transects[Factors.transects$Type=="Outer",],permutations=999,method="bray")
adonis2(Species.transects[Factors.transects$Type=="Inner",]~Stage,data=Factors.transects[Factors.transects$Type=="Inner",],permutations=999,method="bray")

adonis2(Species.transects~Stage,data=Factors.transects,strata=Factors.transects$Site,permutations=999,method="bray")
simper(Species.transects,Factors.transects$Stage)
JJ<-Species.transects[Factors.transects$Stage=="Juvenile",]
FJ<-Factors.transects[Factors.transects$Stage=="Juvenile",]
simper(JJ,FJ$Type)

###########################################################################
#Generic composition - transects

#Reformat data for stacked bar plot
Factors.transects.sum<-rbind(Factors.transects[1,],Factors.transects[6,],Factors.transects[11,],
                             Factors.transects[17,],Factors.transects[23,],Factors.transects[29,],
                             Factors.transects[35,],Factors.transects[41,],Factors.transects[47,],
                             Factors.transects[53,],Factors.transects[59,],Factors.transects[65,],
                             Factors.transects[71,],Factors.transects[77,])
Bar.data1<-cbind(Factors.transects.sum[,1:4],Species.transects.sum)
Bar.data.2<-Bar.data1%>%pivot_longer(cols=c(5:39),names_to="Genus",values_to="Abund")

#Make stacked bar plot - adults
Bar.data.adults<-Bar.data.2[Bar.data.2$Stage=="Adult",]
stack.bar.adult<-ggplot(data=Bar.data.adults,aes(fill=Genus,x=factor(Site),y=Abund))+
  geom_bar(position="fill",stat="identity")+
  theme_classic()+xlab("Site")+ylab(expression(paste(plain("Percent of community"))))+
  scale_y_continuous(labels=scales::percent)+
  theme(legend.position="right")+
  scale_fill_manual(values=unname(polychrome()),name="")+
  scale_x_discrete(limits=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"),guide=guide_axis(n.dodge=2))+
  theme(legend.text=element_text(size=10,face="italic"),legend.title=element_text(size=10))+
  theme(axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12))
stack.bar.adult

#Make stacked bar plot - juveniles
Bar.data.juve<-Bar.data.2[Bar.data.2$Stage=="Juvenile",]
stack.bar.juve<-ggplot(data=Bar.data.juve,aes(fill=Genus,x=factor(Site),y=Abund))+
  geom_bar(position="fill",stat="identity")+
  theme_classic()+ xlab("Site")+ylab(expression(paste(plain("Percent of community"))))+
  scale_y_continuous(labels=scales::percent)+
  theme(legend.position="right")+
  scale_fill_manual(values=unname(polychrome()),name="")+
  scale_x_discrete(limits=c("Risong","Taoch","Mecherchar","Airai","Ngerur","Outer Taoch","Ngelsibel"),guide=guide_axis(n.dodge=2))+
  theme(legend.text=element_text(size=10,face="italic"),legend.title=element_text(size=10))+
  theme(axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12))
stack.bar.juve

#Combine stacked plots into figure
stack.bar<-ggarrange(stack.bar.juve,stack.bar.adult+rremove("ylab"),nrow=1,ncol=2,common.legend=T,legend="right")
stack.bar
#Save image
ggsave("Fig7_PropBar.png",width=12,height=4.5,units=c("in"),bg="White",dpi=300)

#############################################################################
##Upload light and temp data

lpath<-file.choose() #Data_light
Light<-read.csv(lpath)
tpath<-file.choose() #Data_temp
Temp<-read.csv(tpath)

#Format dates for R
Light$Date<-as.Date(Light$Date_time,format='%m/%d/%Y')
Temp$Date<-as.Date(Temp$Date_time,format='%m/%d/%Y')

#Find daily light max
Light_Rmax<-aggregate(Light$Risong~Light$Date,FUN=max)
Light_Rmax$Site<-("Risong")
Light_Rmax$Type<-("Extreme")
colnames(Light_Rmax)<-c("Date","Lux","Site","Type")
Light_Nmax<-aggregate(Light$Ngerur~Light$Date,FUN=max)
Light_Nmax$Site<-("Ngerur")
Light_Nmax$Type<-("Classical")
colnames(Light_Nmax)<-c("Date","Lux","Site","Type")
Light_Tmax<-aggregate(Light$Taoch~Light$Date,FUN=max)
Light_Tmax$Site<-("Taoch")
Light_Tmax$Type<-("Extreme")
colnames(Light_Tmax)<-c("Date","Lux","Site","Type")
Light_Omax<-aggregate(Light$Outer.Taoch~Light$Date,FUN=max)
Light_Omax$Site<-("Outer Taoch")
Light_Omax$Type<-("Classical")
colnames(Light_Omax)<-c("Date","Lux","Site","Type")
Light_Mmax<-aggregate(Light$Mecherchar~Light$Date,FUN=max)
Light_Mmax$Site<-("Mecherchar")
Light_Mmax$Type<-("Extreme")
colnames(Light_Mmax)<-c("Date","Lux","Site","Type")
Light_Xmax<-aggregate(Light$Ngelsibel~Light$Date,FUN=max)
Light_Xmax$Site<-("Ngelsibel")
Light_Xmax$Type<-("Classical")
colnames(Light_Xmax)<-c("Date","Lux","Site","Type")

Light_max=matrix(,nrow=407,ncol=3)
Light_max<-as.data.frame(Light_max)
Light_max$V1<-c(Light_Rmax$Lux,Light_Nmax$Lux,Light_Tmax$Lux,Light_Omax$Lux,Light_Mmax$Lux,Light_Xmax$Lux)
Light_max$V2<-c(Light_Rmax$Site,Light_Nmax$Site,Light_Tmax$Site,Light_Omax$Site,Light_Mmax$Site,Light_Xmax$Site)
Light_max$V3<-c(Light_Rmax$Type,Light_Nmax$Type,Light_Tmax$Type,Light_Omax$Type,Light_Mmax$Type,Light_Xmax$Type)
colnames(Light_max)<-c("Lux","Site","Type")

Lightfig<-ggplot(data=Light_max,aes(x=Site,y=Lux,color=Site))+
  geom_boxplot()+geom_jitter(position=position_jitter(0.1),alpha=0.2)+
  scale_color_manual(values=c("Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Ngerur","Outer Taoch","Ngelsibel"))+
  scale_x_discrete(limits=c("Risong","Taoch","Mecherchar","Ngerur","Outer Taoch","Ngelsibel"),guide=guide_axis(n.dodge=2))+
  theme_bw()+ylab("Daily max. light level (lux)")+
  theme(legend.text=element_text(size=10),legend.title=element_text(size=10))+
  theme(axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12))+
  guides(colour=guide_legend("Site"))
Lightfig
ggsave("Fig3_Light.png", width = 6, height = 4, units=c("in"), bg="White",dpi=300)

leveneTest(Lux~Type,Light_max)
lightaov<-aov(Lux~Type,data=Light_max)
summary(lightaov)
TukeyHSD(lightaov)

#Find daily temp mean 
Temp_Rday<-aggregate(Temp$Risong~Temp$Date,FUN=mean)
Temp_Rday$Site<-("Risong")
colnames(Temp_Rday)<-c("Date","Temp","Site")
Temp_Nday<-aggregate(Temp$Ngerur~Temp$Date,FUN=mean)
Temp_Nday$Site<-("Ngerur")
colnames(Temp_Nday)<-c("Date","Temp","Site")
Temp_Tday<-aggregate(Temp$Taoch~Temp$Date,FUN=mean)
Temp_Tday$Site<-("Taoch")
colnames(Temp_Tday)<-c("Date","Temp","Site")
Temp_Oday<-aggregate(Temp$Outer.Taoch~Temp$Date,FUN=mean)
Temp_Oday$Site<-("Outer Taoch")
colnames(Temp_Oday)<-c("Date","Temp","Site")
Temp_Mday<-aggregate(Temp$Mecherchar~Temp$Date,FUN=mean)
Temp_Mday$Site<-("Mecherchar")
colnames(Temp_Mday)<-c("Date","Temp","Site")
Temp_Xday<-aggregate(Temp$Ngelsibel~Temp$Date,FUN=mean)
Temp_Xday$Site<-("Ngelsibel")
colnames(Temp_Xday)<-c("Date","Temp","Site")

#Weekly means
Temp_Rweek<-Temp_Rday %>%
  group_by(week=floor_date(Date,unit="week")) %>%
  summarize(Mean=mean(Temp))
Temp_Rweek$Site<-("Risong")
Temp_Rweek$Type<-("Extreme")
colnames(Temp_Rweek)<-c("Week","Temp","Site","Type")
Temp_Nweek<-Temp_Nday %>%
  group_by(week=floor_date(Date,unit="week")) %>%
  summarize(Mean=mean(Temp))
Temp_Nweek$Site<-("Ngerur")
Temp_Nweek$Type<-("Classic")
colnames(Temp_Nweek)<-c("Week","Temp","Site","Type")
Temp_Tweek<-Temp_Tday %>%
  group_by(week=floor_date(Date,unit="week")) %>%
  summarize(Mean=mean(Temp))
Temp_Tweek$Site<-("Taoch")
Temp_Tweek$Type<-("Extreme")
colnames(Temp_Tweek)<-c("Week","Temp","Site","Type")
Temp_Oweek<-Temp_Oday %>%
  group_by(week=floor_date(Date,unit="week")) %>%
  summarize(Mean=mean(Temp))
Temp_Oweek$Site<-("Outer Taoch")
Temp_Oweek$Type<-("Classic")
colnames(Temp_Oweek)<-c("Week","Temp","Site","Type")
Temp_Mweek<-Temp_Mday %>%
  group_by(week=floor_date(Date,unit="week")) %>%
  summarize(Mean=mean(Temp))
Temp_Mweek$Site<-("Mecherchar")
Temp_Mweek$Type<-("Extreme")
colnames(Temp_Mweek)<-c("Week","Temp","Site","Type")
Temp_Xweek<-Temp_Xday %>%
  group_by(week=floor_date(Date,unit="week")) %>%
  summarize(Mean=mean(Temp))
Temp_Xweek$Site<-("Ngelsibel")
Temp_Xweek$Type<-("Classic")
colnames(Temp_Xweek)<-c("Week","Temp","Site","Type")

##Edit from here to make temp fig
Temp_week=matrix(,nrow=451,ncol=4)
Temp_week<-as.data.frame(Temp_week)
Temp_week$V1<-c(Temp_Rweek$Week,Temp_Nweek$Week,Temp_Tweek$Week,Temp_Oweek$Week,Temp_Mweek$Week,Temp_Xweek$Week)
Temp_week$V2<-c(Temp_Rweek$Temp,Temp_Nweek$Temp,Temp_Tweek$Temp,Temp_Oweek$Temp,Temp_Mweek$Temp,Temp_Xweek$Temp)
Temp_week$V3<-c(Temp_Rweek$Site,Temp_Nweek$Site,Temp_Tweek$Site,Temp_Oweek$Site,Temp_Mweek$Site,Temp_Xweek$Site)
Temp_week$V4<-c(Temp_Rweek$Type,Temp_Nweek$Type,Temp_Tweek$Type,Temp_Oweek$Type,Temp_Mweek$Type,Temp_Xweek$Type)
colnames(Temp_week)<-c("Week","Temp","Site","Type")

Tempbox<-ggplot(data=Temp_week,aes(x=Site,y=Temp,color=Site))+
  geom_boxplot()+geom_jitter(position=position_jitter(0.1),alpha=0.2)+
  scale_color_manual(values=c("Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Ngerur","Outer Taoch","Ngelsibel"))+
  scale_x_discrete(limits=c("Risong","Taoch","Mecherchar","Ngerur","Outer Taoch","Ngelsibel"),guide=guide_axis(n.dodge=2))+
  theme_bw()+ylab("Weekly mean temp. (\u00B0C)")+
  theme(legend.text=element_text(size=10),legend.title=element_text(size=10))+
  theme(axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12))+
  guides(colour=guide_legend("Site"))
Tempbox

leveneTest(Temp~Type,Temp_week)
tempaov<-aov(Temp~Type,data=Temp_week)
summary(tempaov)
TukeyHSD(tempaov)

Tempfig<-ggplot(data=Temp_week,aes(x=Week,y=Temp,color=Site))+
  geom_line()+geom_point()+
  scale_color_manual(values=c("Risong"="darkred","Ngerur"="darkblue",
                              "Taoch"="firebrick3","Outer Taoch"="dodgerblue2",
                              "Mecherchar"="orangered1","Ngelsibel"="mediumturquoise"),
                     breaks=c("Risong","Taoch","Mecherchar","Ngerur","Outer Taoch","Ngelsibel"))+
  theme_bw()+ylab("Weekly mean temperature (\u00B0C)")+xlab("Date (YYYY-MM)")+
  theme(legend.text=element_text(size=10),legend.title=element_text(size=10))+
  theme(axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+
  theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12))+
  guides(colour=guide_legend("Site"))
Tempfig
ggsave("Fig2_Temp.png", width=12,height=4,units=c("in"),bg="White",dpi=300)

Templightfig<-ggarrange(Tempbox,Lightfig,nrow=2,ncol=1,common.legend=T,legend="right",labels=c("B","C"))
Templightfig
ggsave("Templightfig.png",width=5,height=6,units=c("in"),bg="White",dpi=300)
