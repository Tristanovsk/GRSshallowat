# -*- coding: utf-8 -*-
"""
Spyder Editor

This is a temporary script file.
"""

import pandas as pd
import plotly.graph_objects as go

import plotly.express as px
import plotly.offline as po
import csv


def plot_map(df, param, title='', ctitle='', filename='', **kwargs):

    # df['date_str'] = df.index.get_level_values(0).strftime('%Y-%m-%d')
    # df = df.reset_index(level='ID',inplace=True).dropna()

    data = [
        go.Scattermapbox(lat=df.lat, lon=df.lon, text=df[param], mode='markers',

                           marker=dict(
                               size=15, color=df[param], opacity=1, #cmin=0, cmax=100,
                               # line_width=2,
                               # line_color='grey'
                               colorbar=dict(title_font_size=20,
                                             title=ctitle,
                                             tickfont=dict(size=18)
                                             ),
                              colorscale='spectral_r')
                         ),
    ]

    layout = go.Layout(title_font_size=24,
                       title_text=title,
                       height=700,
                       width=800,
                       mapbox=dict(
                           style="white-bg",
                           bearing=1,
                           center=dict(
                               lat=43.3979814,
                               lon=3.6116494
                           ),
                           pitch=0,
                           zoom=9.9,
                           layers=[
                               {
                                   "below": 'traces',
                                   "sourcetype": "raster",
                                   "source": [
                                       "https://services.arcgisonline.com/arcgis/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}"
                                   ]
                               }, ]),
                       )

    fig = go.Figure(data=data, layout=layout)


    if filename == '':
        po.plot(fig)
    else:
        fig.write_image('/home/arserr/shallowat/shallowat/insitu/map/' + filename + '.png')
        # po.plot(fig, filename=filename)


dataframe_nov = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/map/params_map_nov.csv', sep=',',index_col=0)
dataframe_june = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/map/params_map_june.csv', sep=',',index_col=0)
# dataframe = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/map/params_map_both.csv', sep=',')#index_col=0)

params_nov=dataframe_nov.columns.to_list()
params_nov=params_nov[3:]

params_june=dataframe_june.columns.to_list()
params_june=params_june[2:]

#for p in params_nov :
for p in ['TU_mean_FNU'] :
    plot_map(dataframe_june,p,title='Mission de terrain, Étang de Thau, Juin 2023',ctitle=p,filename=p+'_geoloc')
        
    
    
    
    
    
    