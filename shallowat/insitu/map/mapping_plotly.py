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
                               size=10, color=df[param], opacity=1,
                               # line_width=2,
                               # line_color='grey'
                               colorbar=dict(title_font_size=20,
                                             title=ctitle,
                                             tickfont=dict(size=18),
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
        fig.write_image('/home/arserr/shallowat/shallowat/insitu/map/'+filename + '.png')
        # po.plot(fig, filename=filename)


dataframe = pd.read_csv('/home/arserr/shallowat/shallowat/insitu/map/params.csv', sep=',',index_col=0)

plot_map(dataframe,'a_ref',title='Mission de terrain, Étang de Thau, Nov 2022')

params=dataframe.columns.to_list()
params=params[3:]

for p in params :
    plot_map(dataframe,p,title='Mission de terrain, Étang de Thau, Nov 2022',ctitle=p,filename=p+'_geoloc')