# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ConformalWaterWaves
ismodel(name) = endswith(string(name), "ConformalEuler")
foreach(println, filter(ismodel, names(ConformalWaterWaves)))
foreach(println, ("flat deep water", "flat finite depth", "moving bed", "capillary gravity", "constant vorticity", "forced damped"))
