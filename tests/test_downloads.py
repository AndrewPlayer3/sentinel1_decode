from datetime import datetime
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from viewer_downloads import candidates, orbit_pair, EPOCH


class DownloadTests(unittest.TestCase):
    def test_dates_across_month_boundary(self):
        name = 'S1B_OPER_AUX_POEORB_OPOD_20210330T202915_V20190630T225942_20190702T005942.EOF.zip'
        listing = name+' '+name+' '+name.replace('S1B','S1A')
        self.assertEqual(list(candidates(listing,'S1B','POEORB',datetime(2019,7,1))),[name])
        self.assertFalse(list(candidates(listing,'S1B','POEORB',datetime(2019,7,2,2))))

    @patch('viewer_downloads.precise')
    @patch('viewer_downloads.scene_hours')
    @patch('viewer_downloads.fetch')
    def test_pair_fallback_and_cache(self,fetch,hours,precise):
        hours.return_value = [(datetime(2019,7,k)-EPOCH).total_seconds()/3600 for k in (1,13)]
        def download(url,path,report):
            if url.endswith('/'):
                kind = 'POEORB' if 'POEORB' in url else 'RESORB'
                dates = ['20190630T225942_20190702T005942']
                if kind=='RESORB':
                    dates.append('20190712T225942_20190714T005942')
                path.write_text('\n'.join(f'S1B_OPER_AUX_{kind}_OPOD_20210330T202915_V{d}.EOF.zip'
                                          for d in dates))
            else:
                path.write_text('orbit')
        fetch.side_effect = download
        with TemporaryDirectory() as tmp:
            cache = Path(tmp)
            info = cache/'pass.json'
            info.write_text(json.dumps(dict(source_file='s1b-scene.dat',segments=[
                dict(first_packet_coarse_time=1,first_packet_fine_time=0)])))
            args = [info,info],cache,lambda text:None
            files,kind = orbit_pair(*args)
            self.assertEqual(kind,'RESORB')
            self.assertTrue(all('RESORB' in p for p in files))
            self.assertNotEqual(*files)
            self.assertTrue(precise.called)
            (cache/Path(files[1]).name.replace('RESORB','POEORB')).write_text('orbit')
            fetch.reset_mock()
            self.assertEqual(orbit_pair(*args)[1],'POEORB')
            fetch.assert_not_called()
