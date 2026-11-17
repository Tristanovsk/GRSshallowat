import folium
import pandas as pd
import csv

lon=[3.679900,3.668300,3.660083,3.692367,3.647716,3.619867,3.579583,3.564820,
     3.595467,3.627617,3.6800, 3.6799,3.6683,3.66008333,3.69236667,3.64771667,
     3.61986667,3.57958333,3.56481667,3.59546667,3.62761667]

lat=[43.421150,43.447833,43.431683,43.422317,43.419400,43.407433,43.370700,
     43.379664,43.372350,43.392217, 43.421160, 43.42115,43.44783333,43.43168333,
     43.42231667,43.4194,43.40743333,43.3707,43.37966667,43.37235,43.39221667]


fit = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/cdom_fit_param1.csv',sep=',')
fit= fit.astype(float)
fit=fit.to_numpy()

fit2 = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/cdom_fit_param2.csv',sep=',')
fit2= fit2.astype(float)
fit2=fit2.to_numpy()

m = folium.Map(location=( 43.3979814 , 3.6116494 ),zoom_start=12,tiles='cartodb positron')

for id in range(1,21) :
    if id <12 :
        folium.Marker(location=(lat[id-1],lon[id-1]), popup='PRID'+str(id)+'\na_ref='+str(round(fit[id-1,1],4))+'\nS='+str(round(fit[id-1,2],4))).add_to(m)
    else :
        folium.Marker(location=(lat[id-1],lon[id-1]), colour='red', popup='PRID'+str(id)+'\na_ref='+str(round(fit2[id-11,1],4))+'\nS='+str(round(fit2[id-11,2],4))).add_to(m)

m.add_child(folium.LatLngPopup())
m.save('/home/arserr/shallowat/shallowat/insitu/map/map.html')
