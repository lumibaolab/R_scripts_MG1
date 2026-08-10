#All R script
library(lmerTest)
library(multcompView)
library(multcomp)
library(reshape2)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(vegan)
library(vegan)
library(dplyr)
library(nlme)
library(perm)
library(lme4)
library(emmeans)

#Diversity analyses
mg.d1<-read.csv(file="Final_mg1_data.csv")
mg.df2<-mg.d1 %>% 
  filter(!(mg.d1$sample_id=="FE4" |mg.d1$sample_id=="P7" ))
mg.df2$treat<-as.factor(mg.df2$treat)
options(contrasts = c("contr.sum", "contr.poly"))
#richness
richness.glm<-glm(rich.vegan~treat+Salinity.ppt+elvreltodeepest+pH,
                  data=mg.df2,na.action=na.omit, family=poisson(link = "log"))
anova(richness.glm, test="Chi")
emm1<-emmeans(richness.glm,pairwise~treat,adjust="tukey", alpha=0.05,type="response")
#more centered distribution
hist(mg.df2$enspie) 
#using log link gaussian distribution (due to centered distribution) without plot as fixed effect
enspie.glm3<-glm(enspie~treat+Salinity.ppt+elvreltodeepest+pH,
                 data=mg.df2,na.action=na.omit,family=gaussian(link = "log"))
anova(enspie.glm3,test="F")
em <- emmeans(enspie.glm3, "treat", data=mg.df2)
contrast(em, "pairwise", adjust = "Tukey",alpha=0.05,type="response")

library(DHARMa)
#no significant over or  under dispersion
sim_fmp <- simulateResiduals(enspie.glm3, refit=T) 
testOverdispersion(sim_fmp)

#permanova
#ALL ASV
sp.cols.rt <- grep("asv_", names(mg.df2))
# Square root transformation, Wisconsin double standardization,#this emphasizes the environmental variables
scam.root.mat.all<-vegdist((mg.df2[,sp.cols.rt]), method="bray", binary=FALSE, metaMDS=TRUE, 
                           sqrt.dist=TRUE)
adonis2(scam.root.mat.all~treat+scale(Salinity.ppt)+scale(elvreltodeepest)+scale(pH),by="margin", data=mg.df2, 
        permutations=9999)
#Phylum
#same with class, order and family, but collapsed across taxa levels
phy.d<-read.csv(file="mg1_phylum_final_13Feb.csv")
phy.d2<-phy.d %>% 
  filter(!(phy.d$sample_id=="FE4" |phy.d$sample_id=="P7" ))
as.factor(phy.d2$plot)
options(contrasts = c("contr.sum","contr.poly"))
scam.root.mat<-vegdist((phy.d2[,8:52]), method="bray", binary=FALSE, metaMDS=TRUE, 
                       sqrt.dist=TRUE)
adonis2(scam.root.mat~treat+scale(Salinity.ppt)+scale(elev)+scale(pH),by="margin",data=phy.d2, 
        permutations=9999)
#Log response
#use LRRi
Nrri<-LRRi(C.enspie$enspie,N.enspie$enspie, baseline_phase = C.enspie$enspie, 
           improvement = "increase",bias_correct = TRUE)
Ferri<-LRRi(C.enspie$enspie,Fe.enspie$enspie, baseline_phase = C.enspie$enspie, 
            improvement = "increase",  bias_correct = FALSE)
NPrr<-LRRi(C.enspie$enspie,NP.enspie$enspie, baseline_phase = C.enspie$enspie, 
           improvement = "increase",   bias_correct = FALSE)
Prr<-LRRi(C.enspie$enspie,P.enspie$enspie, baseline_phase = C.enspie$enspie, 
          improvement = "increase",   bias_correct = FALSE)

#-------------------------#
#Indicator species
#-------------------------#
library(indicspecies)
#remove empty sample
asv.indi<-asv.indi %>% 
  filter(!(asv.indi$sample_id=="FE4" |asv.indi$sample_id=="P7" ))
grep("asv", names(asv.indi)) #find the specific columns
asv.d <-asv.indi[,8:21266]
group<-as.factor(asv.indi$treat)
#conduct analysis; restrict to 1 grouping (only by individual treatment)
indic.asv<- multipatt(asv.d, group, max.order=1,
                      func = "r.g", control = how(nperm=9999))
summary(indic.asv)
indic.sum<-as.data.frame(unclass(summary(indic.asv)))
write.table(indic.sum, file="results_indicator_asv.csv", sep=',',quote = FALSE, row.names = F)

#metabolic; center-log transformed data
metab.path<-read.csv(file="Final_metabolic_paths_MG1.csv")
#remove empty sample
metab.path<-metab.path %>% 
  filter(!(metab.path$sample_id=="FE4" |metab.path$sample_id=="P7" ))
metab.d <-clr(metab.path[,8:438])
group<-as.factor(metab.path$treat)

#conduct analysis; restrict to 1 grouping (only by individual treatment)
indic.pathway<- multipatt(metab.d, group, max.order=1,
                          func = "r.g", control = how(nperm=9999))
summary(indic.pathway)
indic.sum<-as.data.frame(unclass(summary(indic.pathway)))
write.table(indic.sum, file="indicator_pathway.csv", sep=',',quote = FALSE, row.names = F)

#functional potential
#log transform abundance
m<-as.matrix(metab.path[,8:438])
metab.path[,8:438] <- ifelse(m > 1, log10(m), m)
#center-log ratio
metab.path[,8:438] <- ifelse(m > 1, clr(m), m)
write.table(metab.path, file="Final_metabolic_MG1_clr.csv", sep=',', row.names=FALSE)
metab.path<-read.csv(file="Final_metabolic_MG1_clr.csv")
#remove empty sample
metab.path<-metab.path %>% 
  filter(!(metab.path$sample_id=="FE4" |metab.path$sample_id=="P7" ))
# Square root transformation, Wisconsin double standardization,#this emphasizes the environmental variables
scam.root.mat.all<-vegdist((metab.path[,8:438]), method="euclidean", binary=FALSE, metaMDS=TRUE, 
                           sqrt.dist=TRUE)
adonis2(scam.root.mat.all~treat+scale(Salinity.ppt)+scale(elev)+scale(pH),by="margin", data=metab.path, 
        permutations=9999)

##FIGURES
#Figures

library(ggplot2)
library(plyr)
library(tidyr)
library(reshape2)
library(dplyr)


###############
#1. FIG 1 PHYLA

df_phylum <- read.csv(file="top_phylum_by_treatment.csv")
phy.plot<-ggplot(data=df_phylum, aes(x=treat, y=relative_abund, color=Phylum, fill=Phylum)) + 
  #scale_color_manual(values=c("black","black","black","black","black"))+   
  #ylim()+
  scale_fill_manual(values=c("thistle4", "cyan1", "gold1", "brown", "blue","azure","darkorchid2","grey9"))+ 
  scale_x_discrete(limits=c("C", "N","P","NP","Fe"),
                   labels=c("C", "N","P","NP","Fe"))+
  geom_bar(position = "stack", stat = "identity", width=0.8, color="black")+
  ylab("Relative Abundance\n")+
  xlab("")+
  guides(fill=guide_legend(nrow=3,byrow=TRUE))+
  theme(axis.text=element_text(size=20), 
        axis.line.y.left=element_line(color="black"),
        axis.line.x.bottom=element_line(color="black"),
        axis.title=element_text(size=20),
        panel.background = element_blank(),
        legend.position = "bottom", legend.text = element_text(size=14),legend.title=element_blank(),
        legend.key.size = unit(6, "pt"),
        legend.key.width = unit(4, 'mm'),
        plot.margin = margin(t = 20,  # Top margin
                             r = 37,  # Right margin
                             #b = 35,  # Bottom margin
                             l = 9))
phy.plot


########
#Figure 2
library(reshape2)
library(ggplot2)
library(gridExtra)
library(cowplot)
library(vegan)
library(VennDiagram)
library(dplyr)
library(plyr)

##########
#Figure 1a
##########
mg.d1<-read.csv(file="Final_mg1_data.csv")
mg.df2<-mg.d1 %>% 
  filter(!(mg.d1$sample_id=="FE4" |mg.d1$sample_id=="P7" ))
mg.df2$treat<-as.factor(mg.df2$treat)

#barplot
logens.ave<-ddply(mg.df2, c("treat"), summarise, N = length (logenspie), mean = mean(logenspie, na.rm=TRUE), 
                  sd= sd(logenspie, na.rm=TRUE), se = var((logenspie)/sqrt(N), na.rm=TRUE))

ens.ave.plot<-ggplot(data=logens.ave, aes(x=treat, y=mean, color=treat, fill=treat)) + 
  scale_color_manual(values=c("black","black","black","black","black"))+   
  ylim(0.0, 7)+
  scale_fill_manual(values=c("white", "black","blue","grey80","brown"))+
  scale_x_discrete(limits=c("C","N","P","NP","Fe"),
                   labels=c("C","N","P","NP","Fe"))+
  geom_bar(stat="identity", position=position_dodge(), width=0.8)+
  geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=0.2, linewidth=0.4)+
  # ylab("ENSPIE (log)\n")+
  labs(y = expression(paste(italic("ENS"["PIE"]), ~ "(log)")))+
  xlab("")+
  theme(axis.text=element_text(size=16), 
        axis.line.y.left=element_line(color="black"),
        axis.line.x.bottom=element_line(color="black"),
        axis.title=element_text(size=16),
        panel.background = element_blank(),legend.position="none")
ens.ave.plot
#ggsave(ens.ave.plot, file="Fig_mg1_div_b.tiff",width = 6, height = 5, units = "in", dpi=400)

##########
#Figure 1b
##########
rr.dt<-read.csv(file="Logrr_LRRi.results_15Oct24.csv")
rr.plot<-ggplot(data=rr.dt, aes(x=treat, y=Est, color=treat, fill=treat)) + 
  scale_color_manual(values=c("black","blue","grey80","brown"))+ylim(-0.1, 2)+
  scale_fill_manual(values=c("black","blue","grey50","brown"))+
  geom_point(aes(size=11))+
  geom_errorbar(aes(ymin=SE+CI_lower, ymax=SE+CI_upper), width=.1) +
  scale_x_discrete(limits=c("N","P","NP","Fe"),
                   labels=c("N","P","NP","Fe"))+
  ylab("LRR")+
  xlab("")+
  theme(legend.position = "none", axis.text=element_text(size=16), 
        axis.line.y.left=element_line(color="black"),
        axis.line.x.bottom=element_line(color="black"),
        axis.title=element_text(size=16))
rr.plot
#ggsave(rr.plot, file="Fig_log_response_ratio_b.tiff",width = 6, height = 5, units = "in")

##########
#Figure 1c
##########
taxa.dt<-read.csv(file="log_response_ratio_taxon_all.csv")
taxa.dt$Taxa<-factor(taxa.dt$Taxa, levels=c("Phylum","Class", "Order", "Family"))
taxa.plot<-ggplot(data=taxa.dt, aes(x=Treat, y=Est, shape=Taxa,fill=Taxa))+
  ylim(-0.1, 1.4)+
  scale_shape_manual(values=c(13,9,17,15))+
  scale_x_discrete(limits=c("N","P","NP","Fe"),
                   labels=c("N","P","NP","Fe"))+
  scale_fill_manual(values=c("blue", "orange", "black", "red"))+
  geom_point(size = 4, position=position_dodge(width=0.5)) +
  geom_errorbar(
    aes(ymin=SE+CI_lower, ymax=SE+CI_upper),
    width = 0.12,
    linetype = "solid",
    position=position_dodge(width=0.5)) +
  ylab("LRR")+
  xlab("")+
  guides(shape = guide_legend(override.aes = list(size = 3) ) )+
  theme(legend.position = "inside", axis.text=element_text(size=16),
        legend.text = element_text(size=9),
        legend.key.size = unit(0.5, 'lines'),
        legend.position.inside = c(0.5, 0.91), legend.title = element_blank(),
        legend.direction = "horizontal",
        axis.line.y.left=element_line(color="black"),
        axis.line.x.bottom=element_line(color="black"),
        axis.title=element_text(size=16))

taxa.plot
#ggsave(taxa.plot, file="Fig_log_response_ratio_taxa_shape.tiff",width = 6, height = 5, units = "in")

###############################
##COMBINE INTO ONE FIGURE 2
###############################
library(ggpubr)
tiff("Figure2a-c_published_final.tiff", width = 90, height = 190, units = 'mm', res = 600)
ggarrange(ens.ave.plot,
          rr.plot,
          taxa.plot,
          vjust=1,
          labels = c("a","b","c",""),
          ncol=1,
          nrow=3,
          widths = c(1,1,1))
dev.off()


##########
#Figure 3
library(vegan)
library(ggplot2)
library(cowplot)
library(dplyr)
library(patchwork)

###########
#Figure 3a
# dbRDA
#ALL ASV
mg.d1<-read.csv(file="Final_mg1_data.csv")
#remove empty sample
mg.df2<-mg.d1 %>% 
  filter(!(mg.d1$sample_id=="FE4" |mg.d1$sample_id=="P7" ))
#make species matrix
sp.cols.rt <- grep("asv_", names(mg.df2))

#options(contrasts = c("contr.sum","contr.poly"))
# Make Bray Curtis dissimilarity matrix 
mg1.mat<-vegdist((mg.df2[,sp.cols.rt]), method="bray", binary=FALSE)

dbRDA_all <- capscale(mg1.mat ~ plot+treat+Salinity.ppt+elvreltodeepest+pH, 
                      data=mg.df2)
#Null Model
#generate one model with NOTHING to explain the braycurtis dm matrix
dbRDA_all.0 <- capscale(mg1.mat~1,data=mg.df2)

#use forward selection to choose which elements of the full model explain a significant amount of variaiton in the unifrac dm by comparing it to the null
dbRDA_all.mg1 <- ordistep(dbRDA_all.0,scope=formula(dbRDA_all),
                          direction="forward",Pin=.1,trace=T,pstep=500000)
dbRDA_all.mg1

#test significance of analysis
anova(dbRDA_all.mg1)
#any rid of NA values?
anyNA(mg.df2)
#make model sumary
B <- summary(dbRDA_all.mg1)
#plot
A.1 <- scores(dbRDA_all.mg1)
A.2 <- A.1$sites
A.3 <- cbind(A.2, mg.df2)
#scores for arows
A.4 <- data.frame(scores(dbRDA_all.mg1, display = "bp"))

# Define the arrow aesthetic mapping
arrow_map <- aes(xend = CAP1, yend = CAP2, x = 0, y = 0, shape = NULL, color = NULL, fill = NULL)
label_map <- aes(x = 1*CAP1, y = 1*CAP2, label = row.names(A.4), shape = NULL, color = NULL, fill = NULL)
arrowhead = arrow(length = unit(0.02, "npc"))

#subset A4 for labeling
A.4 <- A.4[sort(rownames(A.4)),]
A4.sub1 <- A.4[2,]
A4.sub2 <- A.4[1,]

#make plot
p <- ggplot(data = A.3, aes(x = CAP1, y = CAP2))
p.dbrda.mg1<-p +
  geom_point(data = A.3, alpha = 2/5, size=2,
             aes(shape = treat, color=treat, stroke=0.5)) +
  theme_bw() + 
  geom_segment(arrow_map, linewidth = rel(0.7), data = A4.sub2, color = "black", arrow = arrowhead) +
  scale_color_manual(name = "", labels = c("C", "N","P","NP","Fe"),values=c("black", "firebrick","blue","darkgoldenrod1","purple"))+
  geom_text(label_map, size = rel(2), data = A4.sub2, show.legend = FALSE, hjust = 0.7, vjust=5.5, label = c("Water Depth"), nudge_y = 0.3) +
  scale_shape_manual(name = "", labels = c("C", "N","P","NP","Fe"), values=c(8, 9,4,17,0,2))+
  scale_fill_manual(name = "", labels = c("C", "N","P","NP","Fe"),values=c("black", "firebrick","blue","darkgoldenrod1","purple"))+
  xlab(label = paste("CAP1 (", round(B$concont$importance[2,1]*100, digits = 1), "%)", sep="")) +
  ylab(label = paste("CAP2 (", round(B$concont$importance[2,2]*100, digits = 1), "%)", sep=""))+
  guides(fill=guide_legend(nrow=2,byrow=TRUE))+
  theme(axis.text=element_text(size=9), 
        axis.line.y.left=element_line(color="black"),
        axis.line.x.bottom=element_line(color="black"),
        axis.title=element_text(size=9),
        legend.title=element_blank(), legend.position="topleft", 
        legend.text = element_text(size = 9))
p.dbrda.mg1

########################
#Figure 3b.

mg.d1<-read.csv(file="Final_mg1_data.csv")
mg.df2<-mg.d1 %>% 
  filter(!(mg.d1$sample_id=="FE4" |mg.d1$sample_id=="P7" ))
mg.df2$treat<-as.factor(mg.df2$treat)
sp.cols.rt <- grep("asv_", names(mg.df2))
scam.root.mat.all<-vegdist((mg.df2[,sp.cols.rt]), method="bray", binary=FALSE, metaMDS=TRUE, 
                           sqrt.dist=TRUE)
mod <- betadisper(scam.root.mat.all, type="centroid", bias.adjust = FALSE,
                  sqrt.dist = FALSE, add = FALSE, mg.df2$treat)
mod
#Plotting with ggplot the betadisperse

Disp <- summary(mod)

#plot
C.1<- scores(mod,display = "sites")
C.2 <- cbind(C.1, mg.df2)
#get centroids
centroid_scores <- as.data.frame(scores(mod, display = "centroids"))

# Add group columns
centroid_scores$treat <- rownames(centroid_scores)

#Merge centroid coordinates back to site scores for spider segments
plot_data <- merge(C.2, centroid_scores, by = "treat", suffixes = c(".site", ".cent"))

# Calculate convex hulls for each group
df_hull <- C.2 %>%
  group_by(treat) %>%
  slice(chull(PCoA1, PCoA2))

# 4. Plot with ggplot2
disp.p<-ggplot(plot_data, aes(x = PCoA1.site, y = PCoA2.site, color = treat, shape = treat)) +
  geom_segment(aes(xend = PCoA1.cent, yend = PCoA2.cent), alpha = 0.4) +
  geom_point(alpha = 0.4) +
  geom_point(data = plot_data, alpha = 2/5, size=1,
             aes(shape = treat, color=treat)) +
  geom_polygon(data = df_hull, aes(x = PCoA1, y = PCoA2, 
                                   fill = treat, color = treat), 
               alpha = 0.2, linetype = "solid") +
  geom_point(data = centroid_scores, aes(x = PCoA1, y = PCoA2, 
                                         fill = treat, shape=treat, color=treat), size=1) +
  scale_color_manual(name = "", labels = c("C", "N","P","NP","Fe"),values=c("black", "firebrick","blue","darkgoldenrod1","purple"))+
  scale_shape_manual(name = "", labels = c("C", "N","P","NP","Fe"), values=c(8, 9,4,17,0,2))+
  scale_fill_manual(name = "", labels = c("C", "N","P","NP","Fe"),values=c("black", "firebrick","blue","darkgoldenrod1","purple"))+
  theme_minimal() +
  xlim(-0.75,0.2)+
  #ylim(-0.5,0.2)+
  xlab("PCoA1")+
  ylab("PCoA2")+
  theme(axis.text=element_text(size=9), 
        axis.line.y.left=element_line(color="black"),
        axis.line.x.bottom=element_line(color="black"),
        axis.title=element_text(size=9),
        legend.title=element_blank(), legend.position="none", legend.text = element_text(size = 9))

disp.p
#ggsave(disp.p, file="Fig_betadisp.tiff", width = 120, height = 120, units = "mm", dpi=600)

#Combine Figure 3a and 3b
library(ggpubr)
tiff("Figure3_published_final_small.tiff", width = 110, height = 65, units = 'mm', res = 600)
ggarrange(p.dbrda.mg1, disp.p,
          labels = c("a","b"),
          font.label = list(size = 12),
          ncol=2,
          nrow=1,widths = c(1,1.1),common.legend = TRUE, legend="bottom")
dev.off()
######################################

library(ggplot2)
library(plyr)
library(tidyr)
library(reshape2)
library(dplyr)

##################
#Figure 4a
#HEATMAP CLASSES
#################
prop.d<-read.csv(file="mg1_class_top20_prop.csv")
comb.heatmap<-ggplot(prop.d, aes(treat, Class)) +geom_tile(aes(fill = Prop), color='white') +
  scale_fill_gradient(low = "white", high = "black") + 
  scale_x_discrete(limits=c("C", "N","P", "NP","Fe"), 
                   labels=c("C", "N","P", "NP","Fe")) +  
  theme(axis.text=element_text(size=12), axis.line.y.left=element_line(color="black"),
        axis.text.x = element_text(face = "bold"),
        axis.line.x.bottom=element_line(color="black"),
        axis.title=element_text(size=12),
        axis.title.x = element_text(vjust=-0.6),
        legend.text = element_text(size=10)) +
  ylab("")+xlab("")
comb.heatmap

#####################################
#Fig 4b
#TOP 15 metabolic function across all nutrients treaments, all samples
#Bubble plot
#######################################
top.func<-read.csv(file="top15_metabolic_all.csv")
#across all pathways
path.bubble<-ggplot(top.func, aes(x = Nutrient, y = factor(metabolic,
                                                           levels = rev(levels(factor(metabolic)))), size=rel_allabund)) + 
  geom_point(aes(fill = rel_allabund, size=rel_allabund)) + 
  scale_x_discrete(limits=c("C", "N","P", "NP","Fe"), 
                   labels=c("C", "N","P", "NP","Fe")) +
  scale_size_continuous(limits = c(0.1, 2), range = c(0.1,6)) + 
  labs( x= "", y = "", size = "Relative Abundance (%)", fill = "")  +
  guides(fill = "none") +
  theme(axis.text.x = element_text(colour = "black", size = 12, face = "bold", 
                                   vjust = -0.5, hjust = 1), 
        axis.text.y = element_text(colour = "black", size = 11), 
        legend.title=element_blank(), 
        legend.position="bottom", 
        legend.text = element_text(size = 9),
        panel.background = element_rect(color = 'grey'), 
  )
path.bubble
#############
#Combine
library(ggpubr)
tiff("Fig4_Ecosphere_publication_final.tiff", width = 150, height = 180, units = 'mm', res = 600)
ggarrange(comb.heatmap,
          path.bubble,
          labels = c("a","b"),
          font.label = list(size = 12),
          ncol=1,
          nrow=2,
          widths = c(0.7, 1.2), heights=c(1,1.2))
dev.off()

