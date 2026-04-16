
library(bipartite)
library(ggplot2)
library(iNEXT)
library(dplyr)
library(ggpubr)


alldata<-read.csv(file = "all_data_mod.csv", header = T)


# Generate the overall network

webtest<- frame2webs(alldata, varnames = c("Host", "new_vector", "Web_ID", "Value"))

plotweb(webtest$`1`, high.lablength = 0, low.lablength = 0)
plotweb(webtest$`1`, horizontal = T)

# Generate webs by site 
# Filter by site 

MAonly<-filter(alldata, Site.Code=="Mafi Agorve")
MAweb<- frame2webs(MAonly, varnames = c("Host", "new_vector", "Web_ID", "Value"))
lotweb(MAweb$`1`)


AAonly<-filter(alldata, Site.Code=="Abutia Amegame")
AAweb<- frame2webs(AAonly, varnames = c("Host", "new_vector", "Web_ID", "Value"))
plotweb(AAweb$`1`)


# Generate webs by habitat

testvillage<-filter(alldata,Habitat=="Village")
villageweb<- frame2webs(testvillage, varnames = c("Host", "new_vector", "Web_ID"))
plotweb(villageweb$`1`,  high.lablength = 0, low.lablength = 0)
plotweb(villageweb$`1`)


testfarm<-filter(alldata, Habitat=="Farmland")
farmweb<- frame2webs(testfarm, varnames = c("Host", "new_vector", "Web_ID"))
plotweb(farmweb$`1`, high.lablength = 0, low.lablength = 0)
plotweb(farmweb$`1`)



testnear<-filter(alldata,Habitat=="Near-Natural")
nearweb<- frame2webs(testnear, varnames = c("Host", "new_vector", "Web_ID"))
plotweb(nearweb$`1`,  high.lablength = 0, low.lablength = 0)
plotweb(nearweb$`1`)


# Calculate metrics 

villagemetrics<- networklevel(villageweb$`1`, index="ALLBUTDD")
speciesvillagemetrics<- specieslevel(villageweb$`1`, level = "higher", index="ALLBUTD")
View(speciesvillagemetrics)


farmmetrics<- networklevel(farmweb$`1`, index="ALLBUTDD")
speciesfarmmetrics<- specieslevel(farmweb$`1`, level = "lower", index="ALLBUTD")
View(farmmetrics)



nearmetrics<-networklevel(nearweb$`1`, index="ALLBUTDD")
speciesnearmetrics<- specieslevel(nearweb$`1`, level = "lower", index="ALLBUTD")
View(nearmetrics)


#Inext figure
llinextdata<- read.csv(file="inextdata.csv", header = T, stringsAsFactors = F)

colnames(allinextdata)<-c("Agricultural interactions", "Agricultural hosts", "Agricultural Diptera", "Near-natural interactions", "Near-natural Hosts", "Near-natural Diptera" )


allinextdataconvert <- iNEXT(allinextdata, q=0, datatype="incidence_freq", se=F)

allinextdataconvert<-iNEXT(allinextdata, q=0, datatype = "incidence_freq")

allhabitatdipterainext<-ggiNEXT(allinextdataconvert, type=1)+
  theme_bw() + 
  xlab("Number of blood meals")+
  ylab("Number of species or interactions")+
  guides(linetype=guide_legend(title="Method"),
         colour=guide_legend(title=""), 
         fill=guide_legend(title=""), 
         shape=guide_legend(title="")) +
  theme(axis.line = element_line(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        panel.background = element_blank(),
        axis.ticks.length = unit(0.25, "cm"),
        axis.line.x = element_line(colour="black", size = 0.1),
        axis.line.y = element_line(colour="black", size = 0.1),
        axis.text = element_text(colour = "black", size = 12),
        axis.title = element_text(colour ="black", size = 12))



allhabitatdipterainext<-allhabitatdipterainext + scale_colour_manual(values=c("cornflowerblue", "cornflowerblue", 
                                                                              "cornflowerblue","orange",
                                                                              "orange","orange"))

allhabitatdipterainext<-allhabitatdipterainext+scale_shape_manual(values=c(15,17,16,
                                                                           15,17,16))

#Diversity and evenness analysis 
diversitydata<-read.csv(file="Diversity data.csv", header = T)


farmdiversity<-filter(diversitydata, Habitat=="Farmland")
villagediversity<-filter(diversitydata, Habitat=="Village")
nearnatdiversity<-filter(diversitydata, Habitat=="Near-Natural")

# H diversity 
farmH<-diversity(farmdiversity[,5:54])
villageH<-diversity(villagediversity[,5:54])
nearnatH<-diversity(nearnatdiversity[,5:54])

farmHlogged<-log(farmH+1)
villageHlogged<-log(villageH+1)
nearnatHlogged<-log(nearnatH+1)

#richness
farmrichness<-specnumber(farmdiversity[,5:54])
villagerichness<-specnumber(villagediversity[,5:54])
nearnatrichness<-specnumber(nearnatdiversity[,5:54])

#evenness
farmevenness<- farmHlogged/log(farmrichness+1)
villageevenness<- villageHlogged/log(villagerichness+1)
neatnarevenness<- nearnatHlogged/log(nearnatrichness+1)



#plotting H values
allhabitatH<-cbind(Farm=farmHlogged,Village=villageHlogged, Nearnatural=nearnatHlogged)

allhabitatH<-as.data.frame(allhabitatH)

colnames(allhabitatH)[3]<-"Near-natural"

Hboxplot<-boxplot(allhabitatH, ylab="Diptera H diversity")


#compare the H and evenness values for habitat 

hcomparison<-read.csv(file = "habitat H comparison1.csv", header = T)
evencomparison<- read.csv(file = "habitat evenness comp.csv", header=T)
evennesmodel<-lm(Value~habitat, data = evencomparison)
summary(lm(Value ~ habitat, data = evencomparison))
anova(lm(Value ~ habitat, data = evencomparison))

Hlinermodel<-glm(H~habitat+distance, data=hcomparison)
Hlinermodel1<-glm(H~habitat, data=hcomparison)
anova(Hlinermodel1, Hlinermodel, test = "Chisq")

plot(glm(H~habitat, data=hcomparison))
summary(Hlinermodel)
Hanova<-aov(evennesmodel)

TukeyHSD(Hanova, "habitat")



#PCA figures

nmds_results_diptera <- metaMDS(comm = diversitydata[, c(5:54 )], try = 20, k=3)               

hostpca<-prcomp(nnmdsdipteradata[, c(5:33 )],   center = TRUE,scale. = TRUE)
diversityPCA1<-prcomp(diversitydata[, c(5:54 )],   center = TRUE,scale. = TRUE)


# -------------------------
# Habitat plot
# -------------------------
biplot1 <- ggbiplot(diversityPCA1,
                    obs.scale = 1,
                    var.scale = 1,
                    scale = 1,
                    groups = diversitydata$Habitat,
                    ellipse = TRUE,
                    circle = FALSE,
                    varname.size = 0,
                    var.axes = FALSE,
                    ellipse.prob = 0.68) +
  
  geom_point(aes(colour = diversitydata$Habitat)) +
  
  scale_colour_brewer(palette = "Set2") +
  
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.grid = element_blank(),
        axis.line = element_line(colour = "black"))

biplot1$layers[[which(sapply(biplot1$layers, function(x)
  "GeomPolygon" %in% class(x$geom)))]]$aes_params$fill <- NA


# -------------------------
# Site plot
# -------------------------
biplot2 <- ggbiplot(diversityPCA1,
                    obs.scale = 1,
                    var.scale = 1,
                    scale = 1,
                    groups = diversitydata$Site,
                    ellipse = TRUE,
                    circle = FALSE,
                    varname.size = 0,
                    var.axes = FALSE,
                    ellipse.prob = 0.68) +
  
  geom_point(aes(colour = diversitydata$Site)) +
  
  scale_colour_brewer(palette = "Set2") +
  
  theme_bw() +
  theme(panel.border = element_blank(),
        panel.grid = element_blank(),
        axis.line = element_line(colour = "black"))

biplot2$layers[[which(sapply(biplot2$layers, function(x)
  "GeomPolygon" %in% class(x$geom)))]]$aes_params$fill <- NA


# -------------------------
# Combine
# -------------------------
(biplot1 | biplot2) +
  plot_annotation(tag_levels = "A")


#####################
#Adonis and anosim calculations

adonis2(conversiondata[, c(2:51 )]~conversiondata$Habitat)
adonis2(diversitydata[, c(5:54 )]~diversitydata$Site)
anosim(nnmdsdipteradata[, c(5:33 )], nnmdsdipteradata$Habitat)

# HiveR figure

hiverdata<-read.csv(file= "disease_edgelist_hivertest.csv", header=T, stringsAsFactors = FALSE)
hivedge<-edge2HPD(hiverdata)
hive2 <- mineHPD(hivedge, option = "rad <- tot.edge.count")
hive3 <- mineHPD(hive2, option = "axis <- source.man.sink")

plotHive(hive3, dr.nodes=T, axLabs = c("Disease","Host", "Biting Diptera"), axLab.pos =0.1,
         bkgnd = "white",method="norm",ch=0.04, axLab.gpar = gpar(col = "black", cex = 0.8))

text(
  x = hive3$nodes$x,
  y = hive3$nodes$y,
  labels = hive3$nodes$lab,
  cex = 0.6,
  pos = 4,
  offset = 0.3,
  col = "black"
)






