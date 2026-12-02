# Fig 3a | Select SN edges for display.
df<-read.table("SN_network.edge_list.txt",header = 1,check.names=F)

###细菌####
bacteria_bacteria <- df[grepl("bacteria", df$source) & grepl("bacteria", df$target), ]
neg <- bacteria_bacteria[grepl("-", bacteria_bacteria$correlation) , ]

bacteria_archaea1 <- df[grepl("bacteria", df$source) & grepl("archaea", df$target), ]
bacteria_archaea2 <-df[grepl("archaea", df$source) & grepl("bacteria", df$target), ]
bacteria_archaea <-rbind(bacteria_archaea1, bacteria_archaea2)
neg <- bacteria_archaea [grepl("-", bacteria_archaea $correlation) , ]


bacteria_fungi1 <- df[grepl("bacteria", df$source) & grepl("fungi", df$target), ]
bacteria_fungi2 <-df[grepl("fungi", df$source) & grepl("bacteria", df$target), ]
bacteria_fungi <-rbind(bacteria_fungi1, bacteria_fungi2)
neg <- bacteria_fungi [grepl("-", bacteria_fungi$correlation) , ]

bacteria_protozoa1 <- df[grepl("bacteria", df$source) & grepl("protozoa", df$target), ]
bacteria_protozoa2 <-df[grepl("protozoa", df$source) & grepl("bacteria", df$target), ]
bacteria_protozoa <-rbind(bacteria_protozoa1, bacteria_protozoa2)
neg <- bacteria_protozoa[grepl("-", bacteria_protozoa$correlation) , ]

bacteria_algae1 <- df[grepl("bacteria", df$source) & grepl("algae", df$target), ]
bacteria_algae2 <-df[grepl("algae", df$source) & grepl("bacteria", df$target), ]
bacteria_algae <-rbind(bacteria_algae1, bacteria_algae2)
neg <- bacteria_algae[grepl("-", bacteria_algae$correlation) , ]


bacteria_invertebrate1 <- df[grepl("bacteria", df$source) & grepl("inver", df$target), ]
bacteria_invertebrate2 <-df[grepl("inver", df$source) & grepl("bacteria", df$target), ]
bacteria_invertebrate <-rbind(bacteria_invertebrate1, bacteria_invertebrate2)
neg <- bacteria_invertebrate[grepl("-", bacteria_invertebrate$correlation) , ]

###古菌####
archaea_archaea <- df[grepl("archaea", df$source) & grepl("archaea", df$target), ]
neg <- archaea_archaea[grepl("-", archaea_archaea$correlation) , ]


archaea_fungi1 <- df[grepl("archaea", df$source) & grepl("fungi", df$target), ]
archaea_fungi2 <-df[grepl("fungi", df$source) & grepl("archaea", df$target), ]
archaea_fungi <-rbind(archaea_fungi1, archaea_fungi2)
neg <- archaea_fungi[grepl("-", archaea_fungi$correlation) , ]


archaea_protozoa1 <- df[grepl("archaea", df$source) & grepl("protozoa", df$target), ]
archaea_protozoa2 <-df[grepl("protozoa", df$source) & grepl("archaea", df$target), ]
archaea_protozoa <-rbind(archaea_protozoa1, archaea_protozoa2)
neg <- archaea_protozoa[grepl("-", archaea_protozoa$correlation) , ]


archaea_algae1 <- df[grepl("archaea", df$source) & grepl("algae", df$target), ]
archaea_algae2 <-df[grepl("algae", df$source) & grepl("archaea", df$target), ]
archaea_algae <-rbind(archaea_algae1, archaea_algae2)
neg <- archaea_algae[grepl("-", archaea_algae$correlation) , ]

archaea_invertebrate1 <- df[grepl("archaea", df$source) & grepl("inver", df$target), ]
archaea_invertebrate2 <-df[grepl("inver", df$source) & grepl("archaea", df$target), ]
archaea_invertebrate <-rbind(archaea_invertebrate1, archaea_invertebrate2)
neg <- archaea_invertebrate[grepl("-", archaea_invertebrate$correlation) , ]

###真菌####
fungi_fungi <- df[grepl("fungi", df$source) & grepl("fungi", df$target), ]
neg <- fungi_fungi[grepl("-", fungi_fungi$correlation) , ]

fungi_protozoa1 <- df[grepl("fungi", df$source) & grepl("protozoa", df$target), ]
fungi_protozoa2 <-df[grepl("protozoa", df$source) & grepl("fungi", df$target), ]
fungi_protozoa <-rbind(fungi_protozoa1, fungi_protozoa2)
neg <- fungi_protozoa[grepl("-", fungi_protozoa$correlation) , ]


fungi_algae1 <- df[grepl("fungi", df$source) & grepl("algae", df$target), ]
fungi_algae2 <-df[grepl("algae", df$source) & grepl("fungi", df$target), ]
fungi_algae <-rbind(fungi_algae1, fungi_algae2)
neg <- fungi_algae[grepl("-", fungi_algae$correlation) , ]

fungi_invertebrate1 <- df[grepl("fungi", df$source) & grepl("inver", df$target), ]
fungi_invertebrate2 <-df[grepl("inver", df$source) & grepl("fungi", df$target), ]
fungi_invertebrate <-rbind(fungi_invertebrate1, fungi_invertebrate2)
neg <- fungi_invertebrate[grepl("-", fungi_invertebrate$correlation) , ]

###藻类####
algae_algae <- df[grepl("algae", df$source) & grepl("algae", df$target), ]
neg <- algae_algae[grepl("-", algae_algae$correlation) , ]

algae_protozoa1 <- df[grepl("algae", df$source) & grepl("protozoa", df$target), ]
algae_protozoa2 <-df[grepl("protozoa", df$source) & grepl("algae", df$target), ]
algae_protozoa <-rbind(algae_protozoa1, algae_protozoa2)
neg <- algae_protozoa[grepl("-", algae_protozoa$correlation) , ]
    
algae_invertebrate1 <- df[grepl("algae", df$source) & grepl("inver", df$target), ]
algae_invertebrate2 <-df[grepl("inver", df$source) & grepl("algae", df$target), ]
algae_invertebrate <-rbind(algae_invertebrate1, algae_invertebrate2)
neg <- algae_invertebrate[grepl("-", algae_invertebrate$correlation) , ]

###原生生物####
protozoa_protozoa <- df[grepl("protozoa", df$source) & grepl("protozoa", df$target), ]
neg <- protozoa_protozoa[grepl("-", protozoa_protozoa$correlation) , ]


protozoa_invertebrate1 <- df[grepl("protozoa", df$source) & grepl("inver", df$target), ]
protozoa_invertebrate2 <-df[grepl("inver", df$source) & grepl("protozoa", df$target), ]
protozoa_invertebrate <-rbind(protozoa_invertebrate1, protozoa_invertebrate2)
neg <- protozoa_invertebrate[grepl("-", protozoa_invertebrate$correlation) , ]

###原生生物####
inver_inver <- df[grepl("inver", df$source) & grepl("inver", df$target), ]
neg <- inver_inver[grepl("-", inver_inver$correlation) , ]
