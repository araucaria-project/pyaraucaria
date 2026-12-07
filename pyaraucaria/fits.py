import os
from collections import OrderedDict
from typing import List, Dict, Union, Optional

from astropy.io import fits
import numpy as np


def save_fits_from_array(
        array, folder: str, file_name: str, header, overwrite: bool = False, dtyp: str = 'int32', pack: bool = False,
        do_not_scale_image_data: bool = False, uint: bool = False,
        scale_back: Optional[bool]  = None) -> None:
    """
    Save fits file from array to selected location.
    Parameters
    ----------
    array - list like image data, example: [[2, 3, 4], [1, 1, 1], [2, 3, 1]]
    folder - folder, where fits will be saved, example: '/home/fits/'
    file_name - file name, with or without extension, example: 'file_no_2233', 'file_no_2233.fits'.
        Without extension '.fits' is added ('.fits.fz' if pack=True). Name '*.fits' with pack=True
        gets '.fz' added. Name '*.fits.fz' requires pack=True, otherwise ValueError is raised.
    header - fits header as dict or astropy fits.Header. Dict values can be a value or
        (value, comment) / [value, comment], example: {"FITS_STD": ("beta_1", "comment"), "TEL": "iris"}
    overwrite - overwrite existing file, default=False
    dtyp - array type [str]:
        'int32' - saved as int32 (default),
        'int16' - saved as int16,
        'sideint16' - unsigned 16 bit data (0..65535), saved as int16 with BZERO=32768 (FITS standard),
        'none' - array saved as it is, without type conversion.
    pack - save as RICE_1 tile-compressed fits (lossless), default=False. Only integer data
        (float data raise ValueError). Image is in HDU 1, primary HDU (HDU 0) is empty.
    do_not_scale_image_data - astropy PrimaryHDU / CompImageHDU parameter
    uint - astropy PrimaryHDU / CompImageHDU parameter
    scale_back - astropy PrimaryHDU / CompImageHDU parameter
    """

    if file_name.endswith('.fits'):
        if pack:
            _file_name = f"{file_name}.fz"
        else:
            _file_name = file_name
    elif file_name.endswith('.fits.fz'):
        if pack:
            _file_name = file_name
        else:
            raise ValueError(f"Name {file_name} is wrong without pack=True parameter")
    else:
        if pack:
            _file_name = f"{file_name}.fits.fz"
        else:
            _file_name = f"{file_name}.fits"

    file_path = os.path.join(folder, _file_name)

    hdr = fits.Header()

    if isinstance(header, dict):
        for n in header.keys():
            try:
                hdr[n] = header[n][0]
                hdr.comments[n] = header[n][1]
            except (LookupError, TypeError):
                hdr[n] = header[n]
    elif isinstance(header, fits.Header):
        hdr = header
    else:
        hdr["OCASTD"] = "No fits header provided"

    if dtyp=='int32':
        narray = np.array(array, dtype=np.int32)
    elif dtyp=='int16':
        narray = np.array(array, dtype=np.int16)
    elif dtyp=='sideint16':
        narray = np.asarray(array).astype(np.uint16)
    elif dtyp=='none':
        narray = array
    else:
        narray = array

    if pack:
        narray = np.asarray(narray)
        if not np.issubdtype(narray.dtype, np.integer):
            raise ValueError(f'RICE_1 lossless needs integer data, got {narray.dtype}')
        fits.HDUList([
            fits.PrimaryHDU(),
            fits.CompImageHDU(data=narray, header=hdr, compression_type='RICE_1',
                              do_not_scale_image_data=do_not_scale_image_data,
                              uint=uint, scale_back=scale_back),
        ]).writeto(file_path, overwrite=overwrite)
    else:
        fits.PrimaryHDU(
            data=narray, header=hdr,
            do_not_scale_image_data=do_not_scale_image_data,
            uint=uint, scale_back=scale_back,
        ).writeto(file_path, overwrite=overwrite)


# Let's Follow the FitS standard version 4, as defined in
# https://fits.gsfc.nasa.gov/fits_standard.html
# https://fits.gsfc.nasa.gov/standard40/fits_standard40aa-le.pdf
# https://heasarc.gsfc.nasa.gov/docs/fcg/common_dict.html may be also useful


def fits_header(
        oca_std="1.1.4",
        obs="OCA",
        obs_lat='',
        obs_lon='',
        obs_elev='',
        origin='CAMK PAN',
        tel_id='',
        utc_now='',
        jd='',
        req_ra='',
        req_dec='',
        epoch='',
        ra_obj='',
        dec_obj='',
        tel_ra='',
        tel_dec='',
        tel_alt='',
        tel_az='',
        airmass='',
        obs_mode='',
        focus='',
        rotator_pos='',
        observer='',
        image_type='',
        obs_type='',
        object='',
        pi_name='',
        sci_prog='',
        obs_id='',
        uobi='',
        n_loops='',
        loop='',
        filter='',
        exp_time='',
        instrume_name='',
        ccd_temp='',
        set_temp='',
        binx='',
        biny='',
        read_mod='',
        gain_mod='',
        gain='',
        r_noise='',
        subraster='',
        comment='',
        scale='',
        saturate='',
        pierside='',
        flat_era='',
        zero_era='',
        dark_era='',
        test='',
        baseline_clamp='',
        sensor_compensation='',
        sensor_port="",
        vertical_shift_speed='',
        rotator_mech_pos='',
        tracking='',
        guiding='',
        dome_az='',
        dome_sht='',
        mirror_cover='',
        fan_mirr='',
        m1_pos1='',
        m1_pos2='',
        m1_pos3='',
        m1_atset='',
        fan_dome='',
        lamp_flat='',
        press_ws='',
        humidity_ws='',
        temp_ws='',
        wind_dir_ws='',
        wind_avg_ws='',
        wind_gust_ws='',
        temp_dome='',
        rhum_dome=''
    ):

    _header = OrderedDict({
        "OCASTD": (oca_std, "OCA FITS HDU standard version"),
        "OBSERVAT": (obs, "Observatory name"),
        "OBS-LAT": (obs_lat, f"[deg] Observatory latitude"),
        "OBS-LONG": (obs_lon, f"[deg] Observatory longitude"),
        "OBS-ELEV": (obs_elev, f"[m] Observatory elevation"),
        "ORIGIN": (origin, "Institution created this FITS file"),
        "TELESCOP": (tel_id, 'Telescope name'),
        "PI": (pi_name, 'Name of the Principal Investigator'),
        "SCIPROG": (sci_prog, 'Name of the science program'),
        "OBS-ID": (obs_id, 'BLOCK-ID.SEQ-ID.LOOP-ID (8.3.2) base64.dec.dec'),
        "UOBI": (uobi, 'Unique observing block id'),
        "DATE-OBS": (utc_now, "DateTime of observation start"),
        "JD": (jd, "Julian date of observation start"),
        "RA": (req_ra, "Requested field RA"),
        "DEC": (req_dec, "Requested field DEC"),
        "EQUINOX": (epoch, '[yr] Equinox of equatorial coordinates'),
        "RA_OBJ": (ra_obj, "Program object RA"),
        "DEC_OBJ": (dec_obj, "Program object DEC"),
        "RA_TEL": (tel_ra, "Telescope mount RA"),
        "DEC_TEL": (tel_dec, "Telescope mount DEC"),
        "ALT_TEL": (tel_alt, "[deg] Telescope mount ALT"),
        "AZ_TEL": (tel_az, "[deg] Telescope mount AZ"),
        "AIRMASS": (airmass, 'Airmass'),
        "OBSMODE": (obs_mode, "Observation mode"),  # values exampl.: "TRACKING, GUIDING, JITTER or ELSE"
        "OBSERVER": (observer, 'Observers who acquired the data'),
        "IMAGETYP": (image_type, 'Image type'), # values exampl.: zero, flat, dark, science, focus
        "OBSTYPE": (obs_type, 'Observation type'),  # values exampl.: science, test, calib, art
        "OBJECT": (object, 'Object name'),
        # "OBS-PROG": (obs_prog, 'Name of the science project'),
        "NLOOPS": (n_loops, 'Number of all exposures in this sequence'),
        "LOOP": (loop, 'Number of exposure within this sequence'),
        "FILTER": (filter, 'Filter'),
        "EXPTIME": (exp_time, "[s] Executed exposure time"),
        "INSTRUME": (instrume_name, 'Instrument name'),  # full instrument name, like: 'Andor iKon-L DW936_BV'
        "T-CAM": (ccd_temp, '[deg C] Temperature - current ccd/cmos'),
        "T-CAMSET": (set_temp, '[deg C] Temperature - set ccd/cmos'),
        "XBINNING": (binx, 'Ccd binx'),
        "YBINNING": (biny, 'Ccd biny'),
        "READ-MOD": (read_mod, 'Readout mode'),
        "GAIN-MOD": (gain_mod, 'Gain mode'),
        "GAIN": (gain, '[e-/ADU] Gain'),
        "RON": (r_noise, '[e-/read] Readout noise'),
        "SUBRASTR": (subraster, 'Subraster size'),
        "SCALE": (scale, '[arcsec/pixel] Image scale'),
        "SATURATE": (saturate, 'Data value at which saturation occurs'),
        "FLAT_ERA": (flat_era, 'FLAT images era, increases on changes'),
        "ZERO_ERA": (zero_era, 'ZERO images era, increases on changes'),
        "DARK_ERA": (dark_era, 'DARK images era, increases on changes'),
        "CCD-BLCL": (baseline_clamp, 'Baseline clamp'),
        "CCD-SCMP": (sensor_compensation, 'Sensor compensation'),
        "CCD-PORT": (sensor_port, 'Sensor port (amplifier)'),
        "CCD-VSSP": (vertical_shift_speed, '[us/pixel] Vertical shift speed'),
        "FOCUS": (focus, "Focuser position"),
        "ROTATOR": (rotator_pos, "[deg] Rotator position"),
        "ROT-MECH": (rotator_mech_pos, '[deg] Rotator mechanical position'),
        "PIERSIDE": (pierside, 'EQ mount side of pier'),
        "TRACKING": (tracking, 'Mount tracking:  T=on F=off'),
        "GUIDING": (guiding, 'Guiding status:  1=on 0=off'),
        "DOME-AZ": (dome_az, '[deg] Dome azimuth, 0 is North'),
        "DOME-SHT": (dome_sht, 'Dome: 0,2=open(ing) 1,3=close(ing) 4&5=err'),
        "MIRR-COV": (mirror_cover, 'Mirror cover: 0&4=unkn 1=closed 2=move 3=open'),
        "FAN-MIRR": (fan_mirr, 'Ventilator mirror status:  T=on, F=off'),
        "M1-POS1": (m1_pos1, '[um] M1 cell motor 1 position'),
        "M1-POS2": (m1_pos2, '[um] M1 cell motor 2 position'),
        "M1-POS3": (m1_pos3, '[um] M1 cell motor 3 position'),
        "M1-ATSET": (m1_atset, 'M1 cell motors at commanded position'),
        "FAN-DOME": (fan_dome, 'Ventilator dome status:  T=on, F=off'),
        "LAMP-FLT": (lamp_flat, 'Dome flat light: 0=unknown 1=off 2=busy 3=on'),
        "P-WS": (press_ws, '[hPa] Pressure - weather station'),
        "RHUM-WS": (humidity_ws, '[%] Relative humidity - weather station'),
        "T-WS": (temp_ws, '[deg C] Temperature - weather station'),
        "WIND-DIR": (wind_dir_ws, '[deg] Wind direction - weather station, 0 is N'),
        "WIND-AVG": (wind_avg_ws, '[m/s] Wind average speed - weather station'),
        "WIND-GUS": (wind_gust_ws, '[m/s] Wind gust - weather station'),
        "T-DOME": (temp_dome, '[deg C] Temperature - dome'),
        "RHUM-DOM": (rhum_dome, '[%] Relative humidity - dome'),
        "TEST": (test, 'Whether it is test frame, 0 or 1'),
        "COMMENT": (comment, 'Comment'),

    })
    # vertical_shift_speed: 134.49  # us/pixel   # header: CCD-VSSP
    # #          vertical_shift_speed: 156.89  # us/pixel
    # baseline_clamp: False  # header: CCD-BLCL
    # sensor_port: "all"  # which amplifier to use: all, bottom-left, bottom-right, top-left, top-right # header: CCD-PORT
    # sensor_compenstation: False  # header: CCD-SCMP

    return _header


def fits_stat(
        array: Union[np.ndarray, List], size: Optional[int] = None,
        min: bool = True, max: bool = True, mean: bool = True, median: bool = True,
        std: bool = True, rms: bool = True , sigma_quantile: bool = True) -> Dict:
    """
    Main fits statistics
    :param array: list like image data, example: [[2, 3, 4], [1, 1, 1], [2, 3, 1]] or numpy array
    :param size: size of sample taken random (if size=None will calculate whole array)
    :param min: array minimum, if True will estimate
    :param max: array maximum, if True will estimate
    :param mean: array mean, if True will estimate
    :param median: array median, if True will estimate
    :param std: array standard deviation, if True will estimate
    :param rms: array standard deviation, if True will estimate
    :param sigma_quantile: array sigma quantile, if True will estimate
    :return: Dict[str, float] with results
    """

    result = {}

    if isinstance(array, list):
        array = np.array(array)

    if size is not None:
        try:
            array = array_random_subset_2d(array, size=size)
        except ValueError:
            pass

    if min:
        result['min'] = float(np.amin(array))

    if max:
        result['max'] = float(np.amax(array))

    if mean:
        result['mean'] = float(np.mean(array))

    if median:
        result['median'] = float(np.median(array))

    if std:
        result['std'] = float(np.std(array))

    if rms:
        result['rms'] = float(np.std(array))

    if sigma_quantile:
        result['sigma_quantile'] = float(np.median(array) - np.quantile(array, 0.159))

    return result


def array_random_subset_2d(array, size: int, replace: bool = False):
    """
    Func randomly selecting points from array
    :param array: 2d numpy array
    :param size: size of subset
    :param replace: with or without replacement
    :return: array random subset
    """
    nrows, ncols = array.shape
    row_indices = np.random.choice(nrows, size=size, replace=replace)
    col_indices = np.random.choice(ncols, size=size, replace=replace)
    return array[row_indices, col_indices]


def read_data_from_fits_file(file: str, only_hdr: bool = False) -> Optional[Dict]:
    try:
        if not os.path.exists(file) and os.path.exists(f'{file}.fz'):
            file = f'{file}.fz'
        with fits.open(file) as hdul:
            hdu = hdul[0]
            if hdu.header.get('NAXIS', 0) == 0 and len(hdul) > 1 \
                    and isinstance(hdul[1], fits.CompImageHDU):
                hdu = hdul[1]
            head = hdu.header
            if only_hdr:
                arr = None
            else:
                arr = np.asarray(hdu.data)
        return {'header': head, 'array': arr}
    except OSError:
        return None
