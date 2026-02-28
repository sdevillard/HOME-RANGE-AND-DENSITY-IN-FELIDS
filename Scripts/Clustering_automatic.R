
Clustering <- function(sp){
  
  #1. Import file
  HR.i <- HRmean[HRmean$Species == sp,]
  PD.i <- PD[PD$Species == sp,]
  HRPD.i <- rbind(HR.i[, c("Latitude", "Longitude")], PD.i[, c("Latitude", "Longitude")])
  
  
  #2. Clustering using HRS records as centroids
  clustHRcentroid <- kmeans(x=HRPD.i, centers = unique(HR.i[, c("Latitude", "Longitude")]))
  HR.i$clustHR <- clustHRcentroid$cluster[1:nrow(HR.i)]
  PD.i$clustHR <- clustHRcentroid$cluster[(nrow(HR.i) + 1):nrow(HRPD.i) ]
  
  # Clustering using PD records as centroids
  clustPDcentroid <- kmeans(x = HRPD.i, centers = unique(PD.i[, c("Latitude", "Longitude")]))
  HR.i$clustPD <- clustPDcentroid$cluster[1:nrow(HR.i)]
  PD.i$clustPD <- clustPDcentroid$cluster[(nrow(HR.i) + 1):nrow(HRPD.i)]
  
  
  #3. Join unassigned data points
  xx <- HR.i[,c("Longitude", "Latitude")]
  yy <- PD.i[,c("Longitude", "Latitude")]
  distances <- distm(xx,yy)
  
  #We get both the identity and the distance to the nearest point. 1 row per HRS estimate.
  HR.i$min.distance <- apply(distances, 1, min)
  PD.i$min.distance <- apply(distances, 2, min)
  
  #Which is the closest point?
  HR.i$min.id <- apply(distances, 1, which.min)
  PD.i$min.id <- apply(distances, 2, which.min)
  
  orphelinHR <- function(){
    return(
      unique(c(
        HR.i[ !(HR.i$clustHR %in% PD.i$clustHR), "clustHR" ], #Clusters in HR.i not in PD.i
        PD.i[ !(PD.i$clustHR %in% HR.i$clustHR), "clustHR"] #Clusters in PD.i not in HR.i
      ))
    )
  }
  
  orphelinPD <- function(){
    return(
      unique(c(
        HR.i[ !(HR.i$clustPD %in% PD.i$clustPD), "clustPD" ], #Clusters in HR nos present in PD
        PD.i[ !(PD.i$clustPD %in% HR.i$clustPD), "clustPD"]
      ))
    )
  }
  #Initialization
  orphelin_clusters_HRcentroids <- orphelinHR()
  orphelin_clusters_PDcentroids <- orphelinPD()
  
  
  
  pops <- c(HR.i$id_pop, PD.i$pop_id)
  
  dist <- sapply(pops, function(p){
    if (p %in% HR.i$id_pop){
      distance <- HR.i$min.distance[HR.i$id_pop == p]
    } else {
      distance <- PD.i$min.distance[PD.i$pop_id == p]
    }
  })
  
  pop_sorted <- pops[order(dist)]
  
  #For each population, look if there is an assigned cluster, otherwise, assign the cluster of its closest point.
  
  for (p in pop_sorted){
    
    if (p %in% HR.i$id_pop){ 
      clust <- HR.i$clustHR[HR.i$id_pop == p]
      if (clust %in% orphelin_clusters_HRcentroids){ #Is there an assigned cluster?
        id_closest <- HR.i$min.id[HR.i$id_pop == p] #If yes, we look at the closest point...
        HR.i[HR.i$id_pop == p, "clustHR"] <- PD.i[id_closest, "clustHR"] #And the population takes the cluster of the closest point from the PD.i table
        
        #Do not forget to initialize the orphelin clusters, because the assignation has changed.
        orphelin_clusters_HRcentroids <- orphelinHR()
      }
      
    } else {
      clust <- PD.i$clustHR[PD.i$pop_id == p]
      if (clust %in% orphelin_clusters_HRcentroids){
        id_closest <- PD.i$min.id[PD.i$pop_id == p]
        PD.i[PD.i$pop_id == p, "clustHR"] <- HR.i[id_closest, "clustHR"]
        orphelin_clusters_HRcentroids <- orphelinHR()
      }
    }
    
  }
  
  #The same for PD-based clusters
  
  for (p in pop_sorted){
    
    if (p %in% HR.i$id_pop){ 
      clust <- HR.i$clustPD[HR.i$id_pop == p]
      if (clust %in% orphelin_clusters_PDcentroids){
        id_closest <- HR.i$min.id[HR.i$id_pop == p]
        HR.i[HR.i$id_pop == p, "clustPD"] <- PD.i[id_closest, "clustPD"]
        orphelin_clusters_PDcentroids <- orphelinPD()
      }
      
    } else {
      clust <- PD.i$clustPD[PD.i$pop_id == p]
      if (clust %in% orphelin_clusters_PDcentroids){
        id_closest <- PD.i$min.id[PD.i$pop_id == p]
        PD.i[PD.i$pop_id == p, "clustPD"] <- HR.i[id_closest, "clustPD"]
        orphelin_clusters_PDcentroids <- orphelinPD()
      }
    }
    
  }
  
  
  #4. Informations about the clusters.
  #Cordinates of the centroid. For each dataset (HR.i or PD.i), we take the cordinates of the centroid of the corresponding cluster, whether this cluster was created through HR or PD locations.
  centersHR <- data.frame(clustHRcentroid$centers)
  centersPD <- data.frame(clustPDcentroid$centers)
  
  HR.i$c.centroidHR <- sapply(1:nrow(HR.i), function(i){
    clustHR <- HR.i$clustHR[i]
    latlong <- paste(centersHR$Latitude[clustHR], "_", centersHR$Longitude[clustHR], sep = "")
    return (latlong)
  })
  
  HR.i$c.centroidPD <- sapply(1:nrow(HR.i), function(i){
    clustPD <- HR.i$clustPD[i]
    latlong <- paste(centersPD$Latitude[clustPD], "_", centersPD$Longitude[clustPD], sep = "")
    return (latlong)
  })
  
  PD.i$c.centroidHR <- sapply(1:nrow(PD.i), function(i){
    clustHR <- PD.i$clustHR[i]
    latlong <- paste(centersHR$Latitude[clustHR], "_", centersHR$Longitude[clustHR], sep = "")
    return (latlong)
  })
  
  PD.i$c.centroidPD <- sapply(1:nrow(PD.i), function(i){
    clustPD <- PD.i$clustPD[i]
    latlong <- paste(centersPD$Latitude[clustPD], "_", centersPD$Longitude[clustPD], sep = "")
    return (latlong)
  })
  
  
  #Distance with the centroid
  
  HR.i$d.centroidHR <- sapply(1:nrow(HR.i), function(i){
    clustHR <- HR.i$clustHR[i]
    distance <- geosphere :: distm(HR.i[i,c("Longitude", "Latitude")],
                                   centersHR[clustHR, c("Longitude", "Latitude")])
    return (as.numeric(distance))
  })
  
  HR.i$d.centroidPD <- sapply(1:nrow(HR.i), function(i){
    clustPD <- HR.i$clustPD[i]
    distance <- geosphere :: distm(HR.i[i,c("Longitude", "Latitude")],
                                   centersPD[clustPD, c("Longitude", "Latitude")])
    return (as.numeric(distance))
  })
  
  PD.i$d.centroidHR <- sapply(1:nrow(PD.i), function(i){
    clustHR <- PD.i$clustHR[i]
    distance <- geosphere :: distm(PD.i[i,c("Longitude", "Latitude")],
                                   centersHR[clustHR, c("Longitude", "Latitude")])
    return (as.numeric(distance))
  })
  
  PD.i$d.centroidPD <- sapply(1:nrow(PD.i), function(i){
    clustPD <- PD.i$clustPD[i]
    distance <- geosphere :: distm(PD.i[i,c("Longitude", "Latitude")],
                                   centersPD[clustPD, c("Longitude", "Latitude")])
    return (as.numeric(distance))
  })
  
  #6. Give a unique name to the clusters.
  HR.i$clustHR <- paste(sp, HR.i$clustHR, sep = "_")
  HR.i$clustPD <- paste(sp, HR.i$clustPD, sep = "_")
  PD.i$clustHR <- paste(sp, PD.i$clustHR, sep = "_")
  PD.i$clustPD <- paste(sp, PD.i$clustPD, sep = "_")
  
  return(list(HR.i, PD.i))
  
}

