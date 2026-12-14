"""Static-sky checks for the W84 7 February 2021 position.

Run with a directory containing the reference CSV and control FITS images.
The coordinates below are the rounded measured position in the ADES file.
"""
from pathlib import Path
import json
import sys
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.signal import fftconvolve
from scipy.optimize import least_squares
from check_decam_2021 import read_table, col, mad, stamp, build_psf, translate, kernel_for, X, Y, R, digest

POS = np.array([109.2892121, 23.2315917])
DET = np.array([695.78053, 3558.38322])


def control(p, catalog, band):
    with fits.open(p, memmap=False) as hd:
        if len(hd)>2:
            assert hd[0].header['EXPNUM']==943677 and hd[3].header['EXTNAME']=='S31'
            im=hd[3].data[2922:4094,35:1466].astype(float)
            h=hd[3].header.copy()
            h['CRPIX1']-=35
            h['CRPIX2']-=2922
            h['X0']=35
            h['Y0']=2922
        else:
            h=hd[-1].header.copy()
            im=hd[-1].data.astype(float)
            for part in hd:
                if 'CHECKSUM' in part.header:
                    assert part.verify_checksum()==1 and part.verify_datasum()==1
    w=WCS(h)
    xy=w.all_world2pix(np.column_stack([col(catalog,'raMean'),col(catalog,'decMean')]),0,quiet=True)
    loc=w.all_world2pix(POS[None],0)[0]
    mag=col(catalog,band+'MeanPSFMag')
    sig=mad(im)
    good=[]
    for j in np.argsort(mag):
        a,b=xy[j]
        if not (15<mag[j]<21 and 15<a<im.shape[1]-16 and 15<b<im.shape[0]-16 and np.linalg.norm(xy[j]-loc)<340):
            continue
        if sum(np.linalg.norm(xy-xy[j],axis=1)<12)>1:
            continue
        z=stamp(im,xy[j])
        bg=np.nanmedian(z[R>=8])
        if not np.isfinite(z).all() or z.max()-bg<9*sig:
            continue
        def resid(q):
            dx,dy,s,height,c=q
            return ((z-height*np.exp(-.5*((X-dx)**2+(Y-dy)**2)/s**2)-c)/sig).ravel()
        q=least_squares(resid,[*(xy[j]-np.rint(xy[j])),1.8,z.max()-bg,bg]).x
        at=np.rint(xy[j])+q[:2]
        if np.linalg.norm(at-xy[j])>1.8 or not 1.<q[2]<3.2 or not np.isfinite(stamp(im,at,13)).all():
            continue
        good.append([mag[j],a,b,*at,q[2]])
    stars=np.asarray(good)
    assert len(stars)>=2
    offset=np.median(stars[:,3:5]-stars[:,1:3],axis=0)
    psf=build_psf(im,stars)
    center=loc+offset
    sky=np.nanmedian(im)
    xx,yy=np.meshgrid(np.arange(im.shape[1]),np.arange(im.shape[0]))
    r=np.hypot(xx-center[0],yy-center[1])
    ok=(r>25)&(r<140)&(xx>12)&(yy>12)&(xx<im.shape[1]-13)&(yy<im.shape[0]-13)
    ok &= fftconvolve((~np.isfinite(im)).astype(float),(R<=8).astype(float),mode='same')<0.5
    def measure(where):
        i,j=np.rint(where).astype(int)
        assert np.isfinite(stamp(im,where)).all()
        kern=kernel_for(translate(psf,where-[i,j]))
        fl=fftconvolve(np.nan_to_num(im-sky),kern[::-1,::-1],mode='same')
        noise=mad(fl[ok])
        score=(fl-np.median(fl[ok]))/noise
        return dict(xy=where.tolist(),score=score[j,i],peak_3x3=score[j-1:j+2,i-1:i+2].max(),noise=noise)
    res=measure(center)
    zp=[]
    for m,_,_,a,b,_ in stars:
        k=kernel_for(translate(psf,[a-round(a),b-round(b)]))
        flux=np.sum(k*(stamp(im,[a,b])-sky))
        if flux>0:
            zp.append(m+2.5*np.log10(flux))
    res.update(file=p.name,sha256=digest(p),band=band,psf_stars=len(stars),offset_pix=offset.tolist(),
               median_fwhm_px=np.median(stars[:,5])*2.35482,sky_samples=int(ok.sum()))
    res.update(zp=np.median(zp),zp_mad=mad(np.array(zp)),approx_5sigma_mag=np.median(zp)-2.5*np.log10(res['noise']*5))
    if h.get('EXTNAME')=='S31':
        res['fixed_detector_pixel']=measure(DET-[h['X0'],h['Y0']])
    return res


def main(root):
    cat=read_table(root/'ps1_2021.csv')
    files=[('ps1_2102_i.fits','i'),('ps1_2102_r.fits','r'),('200317_022726.fits','r')]
    output=[]
    for name,band in files:
        p=root/name
        if name=='200317_022726.fits' and not p.exists():
            p=root/'c4d_200317_022726_ooi_r_v1.fits.fz'
        output.append(control(p,cat,band))
    cat=read_table(root/'ps1_faint_stack.csv')
    coords=SkyCoord(col(cat,'raStack'),col(cat,'decStack'),unit='deg')
    sep=coords.separation(SkyCoord(*POS,unit='deg')).arcsec
    return dict(pos_deg=POS.tolist(),nearest_stack_as=sep.min(),nearest_stack=cat[np.argmin(sep)],comparisons=output)


if __name__=='__main__':
    data=main(Path(sys.argv[1]))
    print(json.dumps(data,indent=2,allow_nan=False))
