import folium

m = folium.Map(location=( 43.3979814 , 3.6116494 ),tiles='cartodb positron',zoom_start=12)
folium.Marker(location=( 43.421150, 3.679900 ),popup='PRID 1').add_to(m)
folium.Marker(location=( 43.447833, 3.668300 ),popup='PRID 2').add_to(m)
folium.Marker(location=( 43.431683, 3.660083),popup='PRID 3').add_to(m)
folium.Marker(location=( 43.422317, 3.692367 ),popup='PRID 4').add_to(m)
folium.Marker(location=( 43.419400 , 3.647716 ),popup='PRID 5').add_to(m)
folium.Marker(location=(43.407433, 3.619867),popup='PRID 6').add_to(m)
folium.Marker(location=(43.370700, 3.579583),popup='PRID 7').add_to(m)
folium.Marker(location=(43.379664,3.564820),popup='PRID 8').add_to(m)
folium.Marker(location=( 43.372350,  3.595467),popup='PRID 9').add_to(m)
folium.Marker(location=( 43.392217,  3.627617),popup='PRID 10').add_to(m)
m.save("footprint.html")