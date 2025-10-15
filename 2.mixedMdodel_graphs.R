#! /usr/local/bin/R

##############################################################################################################
#                                                                                                            #  
#                                                                                                            #
   COPYRIGHT="Copyright (C) 2025 Institut Pasteur"                                                           #
## ### AUTHORS: A. Vaysse
## ### TEAM: GIIC, Institut Pasteur
## ### Date: 2025
#                                                                                                            #
#  This code is shared under a free software licence:  `                                                     #
#  you can  redistribute it  and/or modify it  under the terms  of the GNU General Public License as         #
#  published by the Free Software Foundation, either version 3 of the License,                               #
#  or (at your option) any later version.                                                                    #
#                                                                                                            #
#  This code is distributed in the hope that it will be useful,  but WITHOUT ANY WARRANTY;  without even     #
#  the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public  #
#  License for more details.                                                                                 #
#                                                                                                            #
#  You should have received a copy of the  GNU General Public License along with this program.  If not, see  #
#  <http://www.gnu.org/licenses/>.                                                                           #
#                                                                                                            #
##############################################################################################################

#########################################################################################
#                                                                                       #
########### SETUP ###########

workingFolder="[See in you computer where you stored the ReadsLength files]"

suppressPackageStartupMessages(
    {
        library(tidyverse)
        library(ggpubr)
        library(patchwork)
        library(scales) # for number() to format numbers with big.mark
        library(ggbeeswarm)
        library(lme4) # for mixed model part
        library(emmeans) # for mixed model part

    }    
)

grouping <- c(
    "562460"="WT",    "571117"="WT",    "579077"="WT",
    "562454"="PolQ",  "565097"="PolQ",  "571116"="PolQ",  "579062"="PolQ",
    "565105"="XRCC4", "565109"="XRCC4", "569668"="XRCC4", "581411"="XRCC4",
    "565108"="XR-P",  "569665"="XR-P",  "579061"="XR-P", 
    TM17="WT", TM22="WT", 
    TM18="PolQ", TM23="PolQ", 
    TM19="Shld1", TM24="Shld1", TM27="Shld1", TM28="Shld1", 
    TM20="Shld1_Polq", TM21="Shld1_Polq", TM25="Shld1_Polq", TM26="Shld1_Polq"
)

groupColors <- c(
    "WT"="#034ca7ff",
    "PolQ"="#55cdfaff",
    "XRCC4"="#929000ff",
    "XR-P"="#f95b00ff",
    "Shld1"="#fbc200ff",
    "Shld1_Polq"="#ff9300ff"
)
groupGraphName <- c(
    "WT"=expression(WT),
    "PolQ"=expression(Polq^"-/-"),
    "XRCC4"=expression(Xrcc4^"-/-"),
    "XR-P"=expression(Xrcc4^"-/-" ~ Polq^"-/-"),
    "Shld1"=expression(Shld1^"-/-"),
    "Shld1_Polq"=expression(Shld1^"-/-" ~ Polq^"-/-")
)

groupOrder <- c("WT","PolQ","XRCC4","XR-P","Shld1","Shld1_Polq")

options(repr.plot.height=10, repr.plot.width=20)

setwd(workingFolder)

#                                                                                       #
#########################################################################################

#########################################################################################
#                                                                                       #
########### data input ###########


IgG1_files <- grep(pattern = "IgG1", x = list.files('lengths'), value = T)

smpID <- sub(pattern = "_IgG1.matchingReadsLength",replacement = "",x =  IgG1_files)
smpID <- sub(pattern = ".*bc20.._",replacement = "",x =  smpID)

smpID <- data.frame(do.call(rbind, strsplit(smpID, "_",fixed=T)))
names(smpID) <- c("ID", "group")
smpID$files <- unlist(paste0("lengths/",IgG1_files))

readLengths <- do.call(rbind,apply(X = smpID, MARGIN = 1, FUN = function(x){data.frame(ID=x[["ID"]], group=x[["group"]], RL= scan(x[["files"]]))})) #, ordering=x[["order"]]
#table(readLengths$group)

readLengths <- readLengths %>% mutate(group=sub(pattern = "POLQ" , replacement = "PolQ" , x = group))

readLengths <- readLengths %>% mutate(group=factor(group,levels = groupOrder)) %>% arrange(group)

readLengths$manip <- "data_2022"

#                                                                                       #
#########################################################################################

#########################################################################################
#                                                                                       #
########### mixed model statistics ###########


mixedModel       <- lmer(formula = RL~group+(1|ID), data = readLengths)

readLengths$resid <- residuals(mixedModel)
ggarrange(
    ggplot(readLengths, aes(x=ID, y=resid))+geom_boxplot() + geom_hline(yintercept = 0, colour="red"),
    ggqqplot(readLengths$resid)
)

#print("Significant tests")
suppressMessages(
    {
        test_all_randm <- pairs(emmeans(mixedModel, "group")) %>% as.data.frame()
    }
)

test_all_signif_together_randm <- test_all_randm %>% 
   separate(col = contrast, into = c("group1","group2"), sep = " - ")  %>% 
   mutate(group1=gsub(pattern = "\\(|\\)", replacement = "", x = group1), group2=gsub(pattern = "\\(|\\)", replacement = "", x = group2))

#                                                                                       #
#########################################################################################

#########################################################################################
#                                                                                       #
########### read length graphs ###########


for_p_Plot <- test_all_signif_together_randm %>% 
                     filter(p.value<0.05) %>% 
                     mutate(pform=format.pval(p.value,3)) %>% 
                     select(group1, group2, pform) %>% 
                     slice(4, 1, 7, 9, 5, 2, 10, 8, 6, 3)

RL_byGroup <- readLengths %>%
   ggplot(aes(x=fct_reorder(group,match(group,groupOrder)), y=RL/1000)) + theme_light() +
   geom_violin(aes(fill=group),width=1, alpha=0.4, show.legend = FALSE) +
   geom_boxplot(aes(fill=group),width=0.1, color="#000000AA", show.legend = FALSE) +
   scale_fill_manual(values= groupColors) + geom_hline(yintercept = c(4942,7160)/1e3, linetype=3) + 
   theme(axis.text.x = element_text(face="bold", size=14, angle=0), axis.text.y = element_text(face="bold", size=14, angle=45), strip.text.y.left= element_text(face="bold", size=14, angle=90))+
   labs(title="Length of reads mapped to the CSR", x = "sample ID and group", y = "Read Length in kb", fill="sample group") +
   scale_x_discrete(breaks=groupOrder, labels = groupGraphName[groupOrder]) +
   stat_pvalue_manual( for_p_Plot, y.position = c(23), step.increase = 0.05, label = "pform", tip.length = 0.01) # becaus of it aes(fill=group), is local aesthtics

RL_byGroup

#                                                                                       #
#########################################################################################

#########################################################################################
#                                                                                       #
########### additional descriptions ###########


# some stats about the read lengths
basic_stats <- readLengths %>% 
  group_by(group) %>%
  summarise(
              N_reads = n(),
              min = min(RL),
              median = median(RL),
              q25 = quantile(RL, 0.25, na.rm=T),
              q75 = quantile(RL, 0.75, na.rm=T),
              max = max(RL),
              mean = mean(RL),
              stdev = sd(RL),
      .groups="drop"
          )  %>% mutate(across(.cols=where(is.numeric), ~ number(.x, big.mark=",")))x
basic_stats

# barplot of % of read length
options(repr.plot.height=7, repr.plot.width=7)
sumGR <- readLengths %>% 
   group_by(group,ID) %>% 
   summarise(n=n(), `%<=7160`=100*length(which(RL<=7160))/n, .groups = "drop_last" ) %>% 
   summarize(m=mean(`%<=7160`), sd=sd(`%<=7160`), .groups = "drop")

sumID <- readLengths %>% 
   group_by(group,ID) %>% 
   summarise(n=n(), `%<=7160`=100*length(which(RL<=7160))/n, .groups = "drop" )

ggplot(data=sumGR, aes(x=group, y=m)) +
  geom_col(alpha=0.2) +
  geom_errorbar(aes(ymin=m-sd, ymax=m+sd), width=.2)+
  geom_beeswarm(data=sumID, aes(x=group, y=`%<=7160`)) +
  theme_light() +
  theme(axis.text.x = element_text(face = "bold", size = 14, angle = 90)) 
#                                                                                       #
#########################################################################################