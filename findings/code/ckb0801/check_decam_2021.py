"""Replay the 7 February 2021 W84 candidate from InstCal pixels and local catalogues.

Usage: python check_decam_2021.py DIRECTORY [--json result.json]
See README for archive IDs, file names and extraction. No orbit fit is performed.
"""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import warnings

import numpy as np
from astropy.coordinates import get_body_barycentric, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS, FITSFixedWarning
from scipy.ndimage import shift
from scipy.optimize import least_squares
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree

iers.conf.auto_download = False
warnings.filterwarnings('ignore', category=FITSFixedWarning)
PRED = np.array([109.28918583385544, 23.23156904739416])  # W84, 17-position orbit
PIX = 0.263
Y, X = np.mgrid[-10:11, -10:11]
R = np.hypot(X, Y)


def mad(x):
    return float(1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x))))


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def read_table(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def col(rows, k):
    return np.array([float(r[k] or 'nan') for r in rows])


def images(directory):
    # The small crops store the original WCS with the origin translated.
    # A full mosaic can be used instead. All numbering here is zero-based.
    paths = {}
    for kind, crop in [('ooi','210207_023820.fits'), ('ood','mask_210207.fits'), ('oow','weight_210207.fits')]:
        p = directory / crop
        if not p.exists():
            p = directory / ('c4d_210207_023820_'+kind+'_i_v1.fits.fz')
        with fits.open(p, memmap=False) as hd:
            paths[kind] = dict(file=p.name,sha256=digest(p))
            if len(hd)>2:
                assert hd[0].header['EXPNUM']==964158
                h = hd[3].header.copy()
                assert h['EXTNAME']=='S31'
                assert hd[3].shape[0]>=4094 and hd[3].shape[1]>=1412
                arr=hd[3].data
                if kind=='ooi':
                    arr=arr[2843:4094,0:1412]
                    h['CRPIX2']-=2843
                else:
                    arr=arr[3518:3599,656:737]
                    h['CRPIX1']-=656
                    h['CRPIX2']-=3518
            else:
                for unit in hd:
                    if 'CHECKSUM' in unit.header:
                        assert unit.verify_checksum()==1 and unit.verify_datasum()==1
                h=hd[-1].header.copy()
                arr=hd[-1].data
            if kind=='ooi':
                pri=hd[0].header.copy()
                assert pri['EXPNUM']==964158 and pri['PROPID']=='2021A-0149'
                assert pri['TIMESYS']=='UTC' and pri['EXPTIME']==89 and pri['FILTER'].startswith('i ')
                assert arr.shape==(1251,1412) and h['CCDNUM']==3
                image=arr.astype(float)
                w=WCS(h)
                center=w.all_world2pix(PRED[None],0)[0]
            else:
                assert arr.shape==(81,81) and h['EXTNAME']=='S31'
                where=WCS(h).all_world2pix(PRED[None],0)[0]
                assert np.max(np.abs(center-where-[656,675]))<.002
                if kind=='oow':
                    weights=arr.astype(float)
                else:
                    flags=arr.copy()
    assert np.isfinite(weights).all() and (weights>0).all() and (flags==0).all()
    return image,w,pri,center,weights,paths


def stamp(image, xy, radius=10):
    i,j=np.rint(xy).astype(int)
    return image[j-radius:j+radius+1,i-radius:i+radius+1]


def stars(image,w,t,origin,gaia,width_limits=(1.35,2.0)):
    rows = gaia if isinstance(gaia,list) else read_table(gaia)
    ra,dec,p=col(rows,'ra'),col(rows,'dec'),col(rows,'parallax')
    a,b=np.deg2rad(ra),np.deg2rad(dec)
    ex,ey,ez=get_body_barycentric('earth',t).xyz.value
    de=(t.tdb.jyear-2016)*col(rows,'pmra')+p*(ex*np.sin(a)-ey*np.cos(a))
    dn=(t.tdb.jyear-2016)*col(rows,'pmdec')+p*(ex*np.cos(a)*np.sin(b)+ey*np.sin(a)*np.sin(b)-ez*np.cos(b))
    world=np.column_stack([ra+de/(3.6e6*np.cos(b)),dec+dn/3.6e6])
    ref=w.all_world2pix(world,0,quiet=True)
    mask=np.isfinite(ref).all(axis=1)&(col(rows,'ruwe')<1.4)&(col(rows,'phot_g_mean_mag')<20.5)
    sig=mad(image)
    ny,nx=image.shape
    samples=[]
    for k in np.flatnonzero(mask):
        x,y=ref[k]
        if not (24<x<nx-25 and 24<y<ny-25):
            continue
        patch=stamp(image,ref[k])
        bg=np.median(patch[R>=8])
        peak=patch.max()-bg
        if not (22*sig<peak<30000):
            continue
        ij=np.rint(ref[k])
        def residual(q):
            dx,dy,s,level,height=q
            return ((patch-level-height*np.exp(-.5*((X-dx)**2+(Y-dy)**2)/s**2))/sig).ravel()
        sol=least_squares(residual,[*(ref[k]-ij),1.65,bg,peak],
                          bounds=([-3,-3,1,-np.inf,0],[3,3,3,np.inf,1e5]))
        dx,dy,width,_,height=sol.x
        at=ij+np.array([dx,dy])
        if np.linalg.norm(at-ref[k])>1.3 or height<22*sig or not width_limits[0]<width<width_limits[1]:
            continue
        arr=stamp(image,at,13)
        v,u=np.mgrid[-13:14,-13:14]
        rr=np.hypot(u-(at[0]-round(at[0])),v-(at[1]-round(at[1])))
        background=np.median(arr[rr>10])
        sub=arr-background
        if np.max(sub[rr>8])>max(.12*height,7*sig):
            continue
        samples.append((k,*ref[k],*at,width,height,sub[rr<=4].sum(),sub[rr<=8].sum()))
    z=np.array(samples)
    if len(z)<20:
        raise ValueError('Insufficient Gaia references')
    delta=z[:,3:5]-z[:,1:3]
    design=np.column_stack((np.ones(len(z)),(z[:,1:3]-origin)/500))
    good=np.linalg.norm(delta-np.median(delta,axis=0),axis=1)<.50
    for step in range(5):
        coef=np.linalg.lstsq(design[good],delta[good],rcond=None)[0]
        res=delta-design@coef
        if step!=4:
            good &= np.linalg.norm(res,axis=1)<max(.16,4*mad(res[good]))
    z=z[good]
    mat=design[good]
    leverage=np.sum((mat @ np.linalg.inv(mat.T@mat))*mat,axis=1)
    loo=res[good]/(1-leverage[:,None])
    rms=np.sqrt(np.mean(loo**2,axis=0))*PIX
    plate=dict(n_gaia=len(z),rms_loo_pixel_axes_as=rms.tolist(),loo_radial_as=np.linalg.norm(rms),
               affine_at_target_pix=coef[0].tolist(),constant_pix=np.mean(delta[good],axis=0).tolist(),
               center_tie_as=(rms*np.sqrt(np.linalg.inv(mat.T@mat)[0,0])).tolist(),
               median_gaussian_fwhm_as=np.median(z[:,5])*2.35482*PIX)
    ids=z[:,0].astype(int)
    return z,coef,plate,world[ids],[rows[i]['source_id'] for i in ids]


def build_psf(image,z):
    stamps=[]
    for a,b in z[:,3:5]:
        p=stamp(image,[a,b],13)
        v,u=np.mgrid[-13:14,-13:14]
        q=shift(p-np.median(p[np.hypot(u,v)>10]),(round(b)-b,round(a)-a),order=3)[3:-3,3:-3]
        stamps.append(q/q[R<=8].sum())
    psf=np.median(stamps,axis=0)
    psf-=np.median(psf[R>=9])
    psf[R>9]=0.
    return psf/psf.sum()


def translate(psf,xy):
    return shift(psf,xy[::-1],order=3)


def fit(patch,weight,psf,xy,model='psf'):
    use=R<=8
    if model=='small':
        use=R<=5
    if model=='omit_peak':
        use &= ~((X==0)&(Y==0))
    if model=='omit_brightest':
        idx=np.argmax(np.where(R<=3,patch,-np.inf))
        use.flat[idx]=False
    if model=='unweighted':
        weight=np.full_like(weight,np.median(weight))
    level=np.median(patch[R>=7])
    start=[*xy,max(10,(patch-level)[R<=4].sum()),level,0.,0.]
    lo=[-3.5,-3.5,0.,-np.inf,-np.inf,-np.inf]
    hi=[3.5,3.5,np.inf,np.inf,np.inf,np.inf]
    if model=='gaussian':
        start.append(1.65)
        lo.append(.5)
        hi.append(4.)
    def resid(par):
        dx,dy,flux,c,bx,by=par[:6]
        if model=='gaussian':
            shape=np.exp(-.5*((X-dx)**2+(Y-dy)**2)/par[6]**2)
            shape/=shape.sum()
        else:
            shape=translate(psf,par[:2])
        return ((patch-flux*shape-c-bx*X-by*Y)*np.sqrt(weight))[use]
    ls=least_squares(resid,start,bounds=(lo,hi),ftol=1.e-7,xtol=1.e-7,max_nfev=70)
    red=np.sum(ls.fun**2)/(len(ls.fun)-len(ls.x))
    err=np.sqrt(np.diag(np.linalg.pinv(ls.jac.T@ls.jac))*max(1.,red))
    if not ls.success:
        raise ValueError('PSF fit failed')
    return ls.x,err,red


def photometry(image,at,world,z,stars_csv):
    rows=read_table(stars_csv)
    x=SkyCoord(col(rows,'raMean'),col(rows,'decMean'),unit='deg')
    cat=SkyCoord(world,unit='deg')
    idx,sep,_=cat.match_to_catalog_sky(x)
    imag=col(rows,'iMeanPSFMag')[idx]
    ierr=col(rows,'iMeanPSFMagErr')[idx]
    mask=(sep.arcsec<.75)&(ierr>0)&(ierr<.06)&(imag>15.5)&(imag<20.5)&(z[:,8]>0)&(z[:,7]>0)
    zp=imag+2.5*np.log10(np.maximum(z[:,8],1))
    mask &= abs(zp-np.median(zp[mask]))<max(.08,3.5*mad(zp[mask]))
    if np.sum(mask)<10:raise ValueError('Too few PS1 stars')
    zeropt=np.median(zp[mask])
    corr=-2.5*np.log10(np.median(z[mask,8]/z[mask,7]))
    sub=stamp(image,at,14)
    v,u=np.mgrid[-14:15,-14:15]
    radius=np.hypot(u+round(at[0])-at[0],v+round(at[1])-at[1])
    back=sub[(radius>8)&(radius<=14)]
    sky=np.median(back)
    sky_rms=mad(back)
    result=dict(n_ps1=int(mask.sum()),zero_point=zeropt,zp_mad=mad(zp[mask]),corr_mag=corr,sky=sky,sky_rms=sky_rms)
    for r in [3,4,5]:
        total=(sub-sky)[radius<=r].sum()
        n=(radius<=r).sum()
        starflux=[]
        for row in z[mask]:
            a,b=row[3:5]
            p=stamp(image,[a,b],13)
            vv,uu=np.mgrid[-13:14,-13:14]
            rr=np.hypot(uu+round(a)-a,vv+round(b)-b)
            starflux.append((p-np.median(p[rr>10]))[rr<=r].sum())
        adjust=-2.5*np.log10(np.median(z[mask,8]/np.array(starflux)))
        result[str(r)]=dict(flux=total,snr=total/(np.sqrt(n)*sky_rms),
                            mag=zeropt-2.5*np.log10(total)+adjust,correction=adjust)
    return result

def kernel_for(psf):
    use=R<=8
    design=np.column_stack([a[use] for a in (psf,np.ones_like(X),X,Y)])
    kernel=np.zeros_like(psf)
    kernel[use]=np.linalg.pinv(design)[0]
    return kernel


def local_test(im,center,psf):
    # Apply the same filter at the exact predicted sub-pixel phase to the target and controls.
    base=np.rint(center).astype(int)
    kernel=kernel_for(translate(psf, center-base))
    filtered=fftconvolve(np.nan_to_num(im-np.nanmedian(im)),kernel[::-1,::-1],mode='same')
    dy,dx=np.ogrid[:im.shape[0],:im.shape[1]]
    dist=np.hypot(dx-center[0],dy-center[1])
    controls=(dist>42)&(dist<230)
    controls &= (dx>12)&(dx<im.shape[1]-13)&(dy>12)&(dy<im.shape[0]-13)
    zero=np.median(filtered[controls])
    noise=mad(filtered[controls])
    flux=filtered[base[1],base[0]]-zero
    stripe=controls & (abs(dx-base[0])<=3)
    col_noise=mad(filtered[stripe])
    col_flux=filtered[base[1],base[0]]-np.median(filtered[stripe])
    patch=stamp(filtered,base)
    peak=np.unravel_index(np.argmax(patch),patch.shape)
    return dict(flux=flux,sky_mad=noise,score=flux/noise,control_pixels=int(controls.sum()),
                same_columns=col_flux/col_noise,peak_offset_pix=[int(peak[1]-10),int(peak[0]-10)])


def inject(im,center,psf,halves,flux):
    # Two independent halves alternate as the injected PSF. Keep all patches that
    # pass a fixed brightness veto, including faint contaminants and outliers.
    rng=np.random.default_rng(964158)
    level=np.median(im)
    sigma=mad(im)
    samples=[]
    grid=np.array([(i,j) for i in range(125,im.shape[1]-120,28) for j in range(120,im.shape[0]-120,28)])
    for i,j in rng.permutation(grid):
        if np.hypot(i-center[0],j-center[1])<35:
            continue
        p=stamp(im,[i,j])
        if not np.isfinite(p).all() or np.max(abs(p-level))>6*sigma:
            continue
        frac=rng.uniform(-.5,.5,2)
        fake=p+flux*translate(halves[len(samples)%2],frac)
        v,e,chi=fit(fake,np.full_like(p,1/sigma**2),psf,frac)
        samples.append([*(v[:2]-frac)*PIX,v[2]/flux-1,chi])
        if len(samples)==240:
            break
    a=np.asarray(samples)
    return dict(n=len(a),xy_bias_as=np.median(a[:,:2],axis=0).tolist(),
                xy_scatter_as=[mad(a[:,0]),mad(a[:,1])],flux_scatter=mad(a[:,2]),
                radial_p68_as=np.percentile(np.hypot(a[:,0],a[:,1]),68),
                radial_p95_as=np.percentile(np.hypot(a[:,0],a[:,1]),95),
                median_flux_bias=np.median(a[:,2]),n_above_03as=int(sum(np.hypot(a[:,0],a[:,1])>.3)))


def audit(directory):
    image,w,pri,center,weight,hashes=images(directory)
    t=Time(pri['MJD-OBS']+pri['EXPTIME']/172800,format='mjd',scale='utc')
    mid_error=(pri['MJD-END']-pri['MJD-OBS']-pri['EXPTIME']/86400)*43200000
    t2=Time(pri['DATE-OBS'],scale='utc')
    assert abs(mid_error)<.1 and abs((t-t2).sec-pri['EXPTIME']/2)<.002
    gaia=directory/'gaia_2021.csv'
    pst=directory/'ps1_2021.csv'
    z,coef,cal,world,ids=stars(image,w,t,center,gaia)
    bright=z[z[:,6]>40*mad(image)]
    bright=bright[np.argsort(-bright[:,6])]
    assert len(bright)>=20
    halves=[build_psf(image,bright[k::2]) for k in (0,1)]
    psf=build_psf(image,bright)
    pred=center+coef[0]
    pix=np.rint(pred).astype(int)
    patch=stamp(image,pred)
    wt=stamp(weight,pred-[656,675])
    assert np.min(pix-[656,675])>10 and np.max(pix-[656,675])<70
    source=SkyCoord(*PRED,unit='deg')
    def coords(at,constant=False):
        if constant:
            raw=at-np.array(cal['constant_pix'])
        else:
            raw=center+np.linalg.solve(np.eye(2)+coef[1:].T/500,at-pred)
        return SkyCoord(*w.all_pix2world([raw],0)[0],unit='deg')
    fixed=local_test(image,pred,psf)
    runs={}
    for mode in ('psf','half1','half2','gaussian','unweighted','small','omit_peak','omit_brightest'):
        profile=halves[0] if mode=='half1' else halves[1] if mode=='half2' else psf
        p,e,chi=fit(patch,wt,profile,pred-pix,mode)
        pt=coords(pix+p[:2])
        if mode=='psf':
            best=pt
            at=pix+p[:2]
        runs[mode]=dict(ra_deg=pt.ra.deg,dec_deg=pt.dec.deg,xy=(pix+p[:2]).tolist(),
                        flux=p[2],flux_err=e[2],fit_snr=p[2]/e[2],rchi2=chi,
                        centroid_err_pix_axes_as=(e[:2]*PIX).tolist(),
                        en_from_17_as=[v.arcsec for v in source.spherical_offsets_to(pt)],
                        residual_17_as=source.separation(pt).arcsec,
                        from_primary_as=best.separation(pt).arcsec)
        if mode=='gaussian':
            runs[mode].update(fwhm_as=p[6]*2.35482*PIX,err_fwhm_as=e[6]*2.35482*PIX)
    # Verify convergence with widely displaced starting points and a
    # column-by-column sky subtraction on this same detector.
    starts=[]
    for dx in (-2.,0.,2.):
        for dy in (-2.,0.,2.):
            alt,_,_=fit(patch,wt,psf,np.array([dx,dy]))
            starts.append(coords(pix+alt[:2]).separation(best).arcsec)
    fixed['start_grid_max_change_as']=max(starts)
    clean=image-np.nanmedian(image,axis=0)[None,:]
    fixed['column_subtracted_score']=local_test(clean,pred,psf)['score']
    alt,_,_=fit(stamp(clean,pred),wt,psf,pred-pix)
    fixed['column_subtracted_change_as']=coords(pix+alt[:2]).separation(best).arcsec
    # Compare plates made from two alternating subsets in RA order.
    zs=z[np.argsort(world[:,0])]
    offsets=[]
    for group in (zs[::2],zs[1::2]):
        mat=np.column_stack((np.ones(len(group)),(group[:,1:3]-center)/500))
        cf=np.linalg.lstsq(mat,group[:,3:5]-group[:,1:3],rcond=None)[0]
        raw=center+np.linalg.solve(np.eye(2)+cf[1:].T/500,at-center-cf[0])
        offsets.append(SkyCoord(*w.all_pix2world([raw],0)[0],unit='deg').separation(best).arcsec)
    cal['split_plate_shifts_as']=offsets
    cal['constant_to_affine_as']=coords(at,True).separation(best).arcsec
    cal['target_gaussian_to_star_width']=runs['gaussian']['fwhm_as']/cal['median_gaussian_fwhm_as']
    tests=inject(image,pred,psf,halves,runs['psf']['flux'])
    phot=photometry(image,at,world,z,pst)
    phot['header_mag']=phot['4']['mag']+pri['MAGZERO']-phot['zero_point']
    phot['psf_mag']=phot['zero_point']-2.5*np.log10(runs['psf']['flux'])
    phot['mag_error']=float(np.hypot(1.08574*max(1/phot['4']['snr'],1/fixed['score'],tests['flux_scatter']),.05))
    pos=at+[0.,2843.]
    out=dict(utc=t.isot+'Z',mjd=t.mjd,mid_difference_ms=mid_error,origin_pix=[0,2843],full_detector_xy_zero_based=pos.tolist(),
             edge_px=min(*pos,2045-pos[0],4093-pos[1]),reference_17_deg=PRED.tolist(),prediction_xy=pred.tolist(),
             n_psf=len(bright),plate=cal,coefficients=coef.tolist(),fixed=fixed,models=runs,
             injections=tests,photometry=phot,gaia_ids=ids,mask_81px_bad=0,
             weights_81px=np.percentile(weight,[0,50,100]).tolist(),files=hashes,
             gaia_sha256=digest(gaia),ps1_sha256=digest(pst))
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    parser.add_argument('--json',type=Path)
    args=parser.parse_args()
    result=audit(args.directory)
    if args.json:
        args.json.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n',encoding='utf-8')
    for key in ['utc','plate','n_psf','fixed','injections','photometry','edge_px']:
        print(key,result[key])
    for key,r in result['models'].items():
        print(key,r['ra_deg'],r['dec_deg'],'S/N',round(r['fit_snr'],2),'shift',round(r['from_primary_as'],4),'chi2/df',round(r['rchi2'],3))
