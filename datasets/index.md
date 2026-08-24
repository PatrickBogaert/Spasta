<img src="../images/logo&text.png" width=400px>

---

# [&uarr;](../README.md) Spasta.jl - Datasets

Few datasets are included in **Spasta.jl** for the sake of illustration and training. All files are in CSV format and their content is described hereafter. 

[Dyle river](#dyle-river)&nbsp;| 
[Swiss Jura](#swiss-jura)&nbsp;|
[Belgian temperature](#belgian-temperature)&nbsp;| 
[Wolfcamp aquifer](#wolfcamp-aquifer)&nbsp;| 
[Virginia water](#virginia-water)&nbsp;| 

## Dyle river

[&uarr;](#top)
A survey of springwater quality in the Dyle River basin upstream of Archennes (Belgium) was conducted from 1975 to 1983. Calcium, chloride and nitrate concentrations were measured for 68 springs and six years. The predominance of calcium reflects the mineralogical composition of the aquifer. Geology can explain chloride content. Nitrate is probably linked to the use of fertilizers in the area. 

* files: [DyleRiver_Ca.csv](DyleRiver_Ca.csv), [DyleRiver_Cl.csv](DyleRiver_Cl.csv), [DyleRiver_N03.csv](DyleRiver_NO3.csv)

The content of the files has been adapted from the original data (see references).

### Content

* Ca: calcium concentration (in mg/L)
* Cl: chloride concentration (in mg/L)
* NO3: nitrate concentration (in mg/L)
* code: reference for the spring
* x: Easting (relative coordinate, in kilometers)
* y:  Northing (same as above)
* 19xx: year of the measurement

### References

* Navarre, A., Lecomte, P. and Martin, H. Analyse des tendances de données hydrochimiques du bassin de la Dyle en amont d'Archennes, Annales de la Société géologique de Belgique, Vol. 99, No. 2, pp. 299-313, 1976. 
* Goovaerts, P., Sonnet, Ph. and Navarre, A. Factorial kriging analysis of springwater contents in the Dyle River basin, Belgium. Water Resources Research, Vol. 29, No. 7, pp. 2115-2125, 1993.

## Swiss Jura

[&uarr;](#top)
A survey of seven heavy metals (HM's) concentrations in the topsoil was conducted over a 14.5 square km area around La Chaux de Fonds in the Swiss Jura. Samples were collected by combining a square grid and nesting. As shown from the analysis of the 359 samples, spatial patterns and spatial dependence are likely impacted by bedrock types, geological deposits and human activities to a varying extent according to the HM considered.

* file: [SwissJura.csv](SwissJura.csv)

### Content

* X: Easting (relative coordinate, in kilometers)
* Y: Northing (relative coordinate, in kilometers)
* Rock: rock type (1=Argovian; 2=Kimmeridgian; 3=Sequanian; 4=Portlandian; 5=Quaternary)
* Land: land use (1=forest; 2=pasture; 3=meadow; 4=tillage)
* Cd: cadmium concentration (in mg/kg)
* Cu: copper concentration (in mg/kg)
* Pb: lead concentration (in mg/kg)
* Co: cobalt concentration (in mg/kg)
* Cr: chromium concentration (in mg/kg)
* Ni: nickel concentration (in mg/kg)
* Zn: zinc concentration (in mg/kg)

### References

* Atteia, O., Dubois, J.-P. and Webster, R. Geostatistical analysis of soil contamination in the Swiss Jura. Environmental Pollution, Vol. 86, No. 3, pp. 315-327, 1994.

* Webster, R., Atteia, O. and Dubois, J.-P. Coregionalization of trace metals in the soil in the Swiss Jura. European Journal of Soil Science, Vol. 45, No. 2, pp. 205-218, 1994.

## Belgian temperature

[&uarr;](#top)
Thanks to a network of 130 weather stations in Belgium, minimum and maximum temperatures have been collected on a daily basis in 2016. There is a strong negative linear relationship between the altitude and the average temperature of the stations.

* file: [BelgianTemp.csv](BelgianTemp.csv), [BelgiumPolygon.csv](BelgiumPolygon.csv)

### Content

* code: reference code for the weather station
* x: Easting (in meters) based on the Belgian Lambert 2008 projection
* y: Northing (same as above)
* alt: altitude above sea level (in meters)
* temp: average of minimum and maximum temperatures over the whole year 2016 (in °C)

### References

* Royal Meteorological Institute of Belgium: open data access (https://opendata.meteo.be/)

## Wolfcamp aquifer

[&uarr;](#top)
In a study conducted in the eighties by the U.S. Department of Energy, piezometric head measurements were conducted at 85 locations in Texas. The aim was to assess the potential of the Deaf Smith county as a nuclear waste disposal site, while the corresponding aquifer is the main source of water supply for West Texas and is flowing northeastward to Amarillo.

* file: [WolfcampAquifer.csv](WolfcampAquifer.csv)

### Content

* x: Easting (relative coordinate, in miles)
* y: Northing (same as above)
* head: piezometric head (in feet)

### References

* Harper, W.V. and Furr, J.M. Geostatistical analysis of potentiometric data in the Wolfcamp Aquifer of the Palo Duro Basin, Texas. Technical Report BMI/ONWI-587, Bettelle Memorial Institute, Columbus, OH, 1986.
* Cressie, N.A.C. Statistics for Spatial Data. Wiley, New York, pp. 212-214, 1993.

## Virginia water

[&uarr;](#top)
As calcium concentration and pH are key variables for multiple chemical processes in freshwater environments, their values have been compiled for lakes and rivers in Canada and the continental USA. This dataset focus on the state of Virginia. Only locations including at least two measurements at distinct dates have been kept. The means and standard deviations quantify the variability of calcium concentrations and pH values at each location over time. 

* files: [VirginiaWater_Ca.csv](VirginiaWater_Ca.csv), [VirginiaWater_pH.csv](VirginiaWater_pH.csv), [VirginiaPolygon.csv](VirginiaPolygon.csv)

### Content

* lat: latitude (in decimal degrees)
* lon: longitude (in decimal degrees)
* dates: number of distinct dates of measurements (with dates>=2)
* records: number of distinct measurements (with records>=dates)
* mean: mean of the measurements (in mg/L for Ca, unitless for pH)
* std: standard deviation of the measurements (in mg/L for Ca, unitless for pH)

### References

* Guerin, A., Weise, A., Chu, J.W.F., Wilcox, M.A., Greene, E.S. and Therriault, Th.W. High-resolution freshwater dissolved calcium and pH data layers for Canada and the United States. Scientific data, Vol. 11, No. 370, 2024.


