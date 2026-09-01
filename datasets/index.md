<img src="../images/logo&text.png" width=400px>

---

# [&uarr;](../README.md) Spasta.jl - Datasets

Few datasets are included in **Spasta.jl** for illustration and training purposes. All files are in CSV format, and their content is described hereafter. 

[Dyle river](#dyle-river)&nbsp;| 
[Swiss Jura](#swiss-jura)&nbsp;|
[Belgian temperature](#belgian-temperature)&nbsp;| 
[Wolfcamp aquifer](#wolfcamp-aquifer)&nbsp;| 
[Virginia water](#virginia-water)&nbsp;| 

## Dyle river

[&uarr;](#top)
A survey of springwater quality in the Dyle River basin upstream of Archennes (Belgium) was conducted from 1975 to 1983. Calcium, chloride and nitrate concentrations were measured for 68 springs over six years. The predominance of calcium reflects the mineralogical composition of the aquifer. Geology can explain chloride content, while nitrate is likely linked to fertilizer use in the area. 

* files: [DyleRiver_Ca.csv](DyleRiver_Ca.csv), [DyleRiver_Cl.csv](DyleRiver_Cl.csv), [DyleRiver_N03.csv](DyleRiver_NO3.csv)

### Content

* Ca: calcium concentration (in mg/L)
* Cl: chloride concentration (in mg/L)
* NO3: nitrate concentration (in mg/L)
* code: reference for the spring
* x: Easting (relative coordinate, in kilometers)
* y:  Northing (relative coordinate, in kilometers)
* 19xx: year of measurement

The file content has been adapted from the original data (see references).

### References

* Navarre, A., Lecomte, P. and Martin, H. Analyse des tendances de données hydrochimiques du bassin de la Dyle en amont d'Archennes, Annales de la Société géologique de Belgique, Vol. 99, No. 2, pp. 299-313, 1976. 
* Goovaerts, P., Sonnet, Ph. and Navarre, A. Factorial kriging analysis of springwater contents in the Dyle River basin, Belgium. Water Resources Research, Vol. 29, No. 7, pp. 2115-2125, 1993.

## Swiss Jura

[&uarr;](#top)
A survey of seven heavy metals (HM's) concentrations in topsoil was conducted over a 14.5 square km area around La Chaux-de-Fonds in the Swiss Jura. Samples were collected using a combination of a square grid and nested sampling. Analysis of the 359 samples shows that spatial patterns and spatial dependence are likely affected by bedrock types, geological deposits, and human activities, though the extent varies depending on the heavy metal considered.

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
A network of 130 weather stations in Belgium collected daily minimum and maximum temperatures in 2016. There is a strong negative linear relationship between altitude and the average temperature of the stations.

* file: [BelgianTemp.csv](BelgianTemp.csv), [BelgiumPolygon.csv](BelgiumPolygon.csv)

### Content

* code: weather station reference code 
* x: Easting (in meters, Belgian Lambert 2008 projection)
* y: Northing (in meters, Belgian Lambert 2008 projection)
* alt: altitude above sea level (in meters)
* temp: average of minimum and maximum temperatures over 2016 (in °C)

### References

* Royal Meteorological Institute of Belgium: open data access (https://opendata.meteo.be/)

## Wolfcamp aquifer

[&uarr;](#top)
In a study conducted in the 1980's by the U.S. Department of Energy, piezometric head measurements were taken at 85 locations in Texas. The aim was to assess the potential of Deaf Smith County as a nuclear waste disposal site. The corresponding aquifer is the main water source for West Texas and flows northeastward toward Amarillo.

* file: [WolfcampAquifer.csv](WolfcampAquifer.csv)

### Content

* x: Easting (relative coordinate, in miles)
* y: Northing (relative coordinate, in miles)
* head: piezometric head (in feet)

### References

* Harper, W.V. and Furr, J.M. Geostatistical analysis of potentiometric data in the Wolfcamp Aquifer of the Palo Duro Basin, Texas. Technical Report BMI/ONWI-587, Bettelle Memorial Institute, Columbus, OH, 1986.
* Cressie, N.A.C. Statistics for Spatial Data. Wiley, New York, pp. 212-214, 1993.

## Virginia water

[&uarr;](#top)
Calcium concentration and pH are key variables for many chemical processes in freshwater environments. This dataset focuses on lakes and rivers in the state of Virginia. It includes only locations with at least two measurements taken on distinct dates. The means and standard deviations quantify the variability of calcium concentrations and pH values at each location over time.

* files: [VirginiaWater_Ca.csv](VirginiaWater_Ca.csv), [VirginiaWater_pH.csv](VirginiaWater_pH.csv), [VirginiaPolygon.csv](VirginiaPolygon.csv)

### Content

* lat: latitude (in decimal degrees)
* lon: longitude (in decimal degrees)
* dates: number of distinct measurements dates (with dates>=2)
* records: number of distinct measurements (with records>=dates)
* mean: mean of the measurements (in mg/L for Ca, unitless for pH)
* std: standard deviation of the measurements (in mg/L for Ca, unitless for pH)

### References

* Guerin, A., Weise, A., Chu, J.W.F., Wilcox, M.A., Greene, E.S. and Therriault, Th.W. High-resolution freshwater dissolved calcium and pH data layers for Canada and the United States. Scientific data, Vol. 11, No. 370, 2024.


