import folium
import pandas as pd
import csv

lon=[43.421150,43.447833,43.431683,43.422317,43.419400,43.407433,43.370700,43.379664,43.372350,43.392217]
lat=[3.679900,3.668300,3.660083,3.692367,3.647716,3.619867,3.579583,3.564820,3.595467,3.627617]

fit = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/cdom_fit_param.csv',sep=',')
fit= fit.astype(float)
fit=fit.to_numpy()

m = folium.Map(location=( 43.3979814 , 3.6116494 ),zoom_start=12,tiles='cartodb positron')

for id in range(1,11) :
    folium.Marker(location=(lon[id-1],lat[id-1]), popup='PRID'+str(id)+'\na_ref='+str(round(fit[id-1,1],4))+'\nS='+str(round(fit[id-1,2],4))).add_to(m)

m.add_child(folium.LatLngPopup())
m.save('/home/arserr/shallowat/shallowat/insitu/map.html')

with open('param_mapping2.csv', 'w+') as fichier:
    wrt = csv.writer(fichier)
    for i in range (len(lon)):
        wrt.writerow(['',i+1,lat[i],lon[i]])