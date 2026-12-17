"""A to-scale star chart for resolved follow-up in January 2027. No web access."""
from pathlib import Path
import pandas as pd
import numpy as np
from html import escape
from astropy.coordinates import SkyCoord
from astropy import units as u

folder=Path('followup')
refs=[2963391545773334656,2963391958090207488,2963392095529155712,2963439580687575552]
def field():
    g=pd.read_csv('follow/plates/field.csv',dtype={'source_id':str}).set_index('source_id')
    # Propagate the four DR4 positions before drawing the chart.
    stars=pd.read_csv('gaia/dr4/near_astrometry.csv')
    target=pd.read_csv('gaia/dr4/dr4.csv')[stars.columns]
    known=pd.concat([stars,target],ignore_index=True).set_index('source_id')
    pair={32497972:2963392606627366912,32497970:2963392610925224832,
          708386557:2963392606627502720,708386547:2963392297389844736}
    rows=[]
    for yr in (2026.981,2027.02):
        for tic,num in pair.items():
            r=known.loc[num]
            ra=r.ra+(yr-2017.5)*r.pmra/3.6e6/np.cos(np.deg2rad(r.dec))
            dec=r.dec+(yr-2017.5)*r.pmdec/3.6e6
            if tic==32497972:ra0=ra;dec0=dec
            east=(ra-ra0)*np.cos(np.deg2rad(dec0))*3600
            north=(dec-dec0)*3600
            rows.append([yr,tic,num,ra,dec,r.phot_g_mean_mag,east,north,np.hypot(east,north)])
    pd.DataFrame(rows,columns='jyear TIC gaia_id ra_deg dec_deg G east_as north_as separation_as'.split()).to_csv(folder/'field_positions.csv',index=False)
    near=pd.read_csv(folder/'field_positions.csv',dtype={'gaia_id':str,'TIC':str})
    near=near[near.jyear==2027.02].set_index('gaia_id')
    assert len(near)==4
    g['ra_deg']=g.ra+11.02*g.pmra.fillna(0)/(3.6e6*np.cos(np.deg2rad(g.dec)))
    g['dec_deg']=g.dec+11.02*g.pmdec.fillna(0)/3.6e6
    g['G']=g.phot_g_mean_mag
    g['label']=''
    g['TIC']=''
    g['source']='DR3'
    for (idx,a),label in zip(near.iterrows(),['T','1','2','3']):
        g.loc[idx,['ra_deg','dec_deg','G','label','TIC','source']]=[a.ra_deg,a.dec_deg,a.G,label,a.TIC,'DR4']
    for i,r in enumerate(refs):g.loc[str(r),'label']='ABCD'[i]
    center=SkyCoord(*near.iloc[0][['ra_deg','dec_deg']].astype(float).values,unit='deg')
    sc=SkyCoord(g.ra_deg.values,g.dec_deg.values,unit='deg')
    rel=sc.transform_to(center.skyoffset_frame())
    g['east_arcsec']=rel.lon.to_value(u.arcsec)
    g['north_arcsec']=rel.lat.to_value(u.arcsec)
    g['bp_rp_dr3']=g.phot_bp_mean_mag-g.phot_rp_mean_mag
    g=g[(abs(g.east_arcsec)<300)&(abs(g.north_arcsec)<300)&(g.G<=20.5)].copy()
    tab=g[g.label!=''].copy().sort_values('label',key=lambda x:x.map(lambda a:'T123ABCD'.index(a)))
    assert len(tab)==8
    tab[['label','TIC','source','ra_deg','dec_deg','east_arcsec','north_arcsec','G','bp_rp_dr3']].to_csv(folder/'finder-stars.csv',float_format='%.8f')
    lines=['# Region file format: DS9 version 4.1','# TOI-876 at epoch J2027.02. Marks identify sources only. Choose apertures from the actual data.','icrs']
    for a in tab.itertuples():
        rad=4 if a.TIC else 7
        color='cyan' if a.label=='T' else 'yellow' if a.TIC else 'green'
        desc=('TIC '+a.TIC) if a.TIC else 'Guide '+a.label
        lines.append(f'circle({a.ra_deg:.8f},{a.dec_deg:.8f},{rad}") # color={color} text={{{desc}}}')
    (folder/'TOI-876.reg').write_text('\n'.join(lines)+'\n')
    return g,tab

def plot(g,t):
    dark='#102e41';blue='#38576b';mint='#087763';amber='#a7440e';gr='#d8e4e6'
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="958" viewBox="0 0 1100 958" role="img" aria-labelledby="title desc">','<title id="title">Field chart for the 2.143-day TOI-876 transit candidate</title>','<desc id="desc">North up and east left. The main chart spans ten arcminutes and the detail two. Star 1 is 13.7 arcseconds east-southeast of the target.</desc>']
    def rect(x,y,w,h,c,other=''):svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}" {other}/>')
    def label(x,y,s,sz=16,c=dark,b=False,anchor='start',serif=False):
        font='Georgia,serif' if serif else 'Arial,sans-serif'
        svg.append(f'<text x="{x:.2f}" y="{y:.2f}" fill="{c}" font-family="{font}" font-size="{sz}" text-anchor="{anchor}" font-weight="{"bold" if b else "normal"}">{escape(s)}</text>')
    def line(x,y,X,Y,c=gr,w=1):svg.append(f'<line x1="{x:.2f}" y1="{y:.2f}" x2="{X:.2f}" y2="{Y:.2f}" stroke="{c}" stroke-width="{w}"/>')
    def circ(x,y,r,c,edge='none',w=1):svg.append(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{r:.2f}" fill="{c}" stroke="{edge}" stroke-width="{w}"/>')
    rect(0,0,1100,958,'white');rect(0,0,1100,7,mint)
    label(50,44,'TOI-876    /    TIC 32497972',15,mint,True)
    label(1050,44,'FIELD CHART    /    JAN 2027',15,mint,True,'end')
    label(50,93,'Which star dims?',40,dark,serif=True)
    label(1050,90,'ICRS    84.109695°    −24.244881°',20,dark,False,'end')
    label(50,132,'Wide field    ·    10 arcmin',18,blue,True)
    label(650,132,'North up    /    East left',16,blue,False,'end')
    label(690,132,'Central field    ·    2 arcmin',18,blue,True)
    def panel(x,width,span):
        y=151
        k=width/span;cx=x+width/2;cy=y+width/2
        rect(x,y,width,width,'#f4f8f8',f'stroke="{gr}"')
        for i in range(1,10):
            line(x,y+width*i/10,x+width,y+width*i/10,'#e6eeee')
            line(x+width*i/10,y,x+width*i/10,y+width,'#e6eeee')
        if k==1:
            rect(cx-60,cy-60,120,120,'none',f'stroke="{mint}" stroke-dasharray="6 4" stroke-width="1.4"')
        for a in g.sort_values('G',ascending=False).itertuples():
            xx=cx-k*a.east_arcsec;yy=cy-k*a.north_arcsec
            if not (x+2<xx<x+width-2 and y+2<yy<y+width-2):continue
            rad=max(.9,5.9-.71*(a.G-12))*(1 if k==1 else 1.35)
            circ(xx,yy,rad,dark if a.G<18.5 or k>1 else '#758b98')
            if a.label=='' or (k==1 and a.label in '123'):continue
            color=mint if a.label=='T' else amber if a.TIC else blue
            text='TOI-876' if a.label=='T' else a.label
            r=10 if k==1 else 13 if a.label=='T' else 9
            circ(xx,yy,r,'none',color,1.8)
            if a.label=='T' and k==1:
                label(xx,yy-18,text,15,color,True,'middle')
            elif a.label in ('1','2'):
                label(xx-r-8,yy+5,text,17,color,True,'end')
            else:label(xx+r+7,yy+5,text,16,color,True)
        length=60 if k==1 else 10
        yy=y+width-20
        rect(x+10,yy-20,length*k+116,31,'#f4f8f8')
        line(x+20,yy,x+20+length*k,yy,dark,2.4)
        label(x+29+length*k,yy+4,f'{length} arcsec',14,blue)
    panel(50,600,600);panel(690,360,120)
    label(690,544,'Source',14,blue,True);label(780,544,'TIC',14,blue,True);label(931,544,'G',14,blue,True,'end');label(1050,544,'Distance',14,blue,True,'end')
    for i,a in enumerate(t.iloc[:4].itertuples()):
        y=579+i*35
        line(690,y-24,1050,y-24)
        label(690,y,('Target' if i==0 else str(i)),16,mint if not i else amber,True)
        label(780,y,a.TIC,16);label(931,y,f'{a.G:.2f}',16,anchor='end')
        label(1050,y,('Center' if not i else f'{np.hypot(a.east_arcsec,a.north_arcsec):.1f}″'),16,anchor='end')
    rect(690,702,360,49,'#fbf2e9')
    label(702,732,'Star 1 lies 13.1″ east and 4.2″ south.',16,amber,True)
    label(50,797,'Field markers',19,dark,True)
    for i,a in enumerate(t.iloc[4:].itertuples()):
        x=250+196*i
        label(x,797,a.label,17,blue,True)
        label(x+32,797,f'G = {a.G:.2f}',17)
    label(50,834,'A through D mark bright reference positions. Test their stability and color before using them for photometry.',17,blue)
    line(50,859,1050,859)
    label(50,891,'Gaia DR4 for the four central objects and Gaia DR3 for the field to G = 20.5. Positions use available proper motions.',15,blue)
    label(50,918,'Marker sizes indicate brightness. The circles identify stars and do not specify aperture sizes. Check the live field before observing.',15,blue)
    svg.append('</svg>')
    (folder/'TOI-876-finder.svg').write_text('\n'.join(svg)+'\n')

if __name__=='__main__':
    g,t=field()
    print(len(g),'drawn field sources before edge clipping')
    print(t[['label','G','east_arcsec','north_arcsec']].round(3))
    plot(g,t)
