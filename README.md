# Snowcast – daily Alps snow forecast maps

Every morning GitHub downloads the latest ECMWF IFS forecast (open data, ~9 km), renders
snow maps for the Alps and publishes them as a small web app on GitHub Pages. An Android
APK wraps that web app.

- **Fresh**: new snow per calendar day (UTC days), in cm
- **Total**: fresh snow added up from the first forecast day to the chosen day
- **Snow depth**: modelled snow on the ground

Regions: whole Alps, Western Alps (Piedmont/Aosta/Savoie/Valais), Central Alps
(Graubünden/Lombardy/South Tyrol), Tyrol & Bavaria. Edit `pipeline/config.py` to change
regions, places, snow ratio or forecast length.

## One-time setup (≈10 minutes)

1. **Personal GitHub account**: log in with the account you want to use (not the company one).
2. **New repository**: github.com/new → name `snowcast` → **Public** → don't add a README → Create.
   (GitHub Pages needs a public repo on the free plan. Nothing in it is secret.)
3. **Upload the code**: on the empty repo page click *uploading an existing file*, drag in the
   *contents* of the unzipped `snowcast` folder (including the hidden `.github` folder; on
   Windows enable *View → Hidden items* first), then *Commit changes*.
   If `.github` doesn't upload by drag and drop, use GitHub Desktop or
   `git init && git add . && git commit -m init && git push` instead.
4. **Turn on Pages**: Settings → Pages → *Build and deployment* → Source: **GitHub Actions**.
5. **First forecast**: Actions tab → *Daily snow forecast* → *Run workflow*. Takes ~5–10 min.
   The site is then at `https://<your-username>.github.io/snowcast/`.
6. **Android app**: Actions → *Build Android app* → *Run workflow* (or it runs by itself on
   upload). Then on your phone open `https://github.com/<you>/snowcast/releases/tag/app`,
   download `snowcast.apk`, allow installing from your browser, install.
   (Alternative without APK: open the site in Chrome → menu → *Add to home screen*.)

After that it runs by itself: around 10:20 Italian time (00z run) with a retry at 11:50, and an
evening update at about 22:20 (12z run).

## How it works

```
pipeline/snowcast.py     download (ecmwf-opendata) → daily snow → PNG maps + index.json
pipeline/config.py       regions, places, snow ratio, resolution
site/                    the web app (index.html, service worker, manifest)
android/                 WebView wrapper (Java), built by GitHub Actions
.github/workflows/       forecast.yml (daily), apk.yml (app build)
tests/synthetic.py       renders the site from fake data, no network needed
```

- Snowfall `sf` is accumulated metres of water equivalent. Fresh snow for a day is the increase
  over that day × `SNOW_RATIO` (10:1 → 1 mm water = 1 cm snow). Real ratios range from ~7:1 (wet)
  to 20:1 (powder), so treat numbers as a guide.
- Snow depth uses `sd` (water equivalent) with a fixed density of 300 kg/m³.
- 0.1° data appears about 2 hours after the 0.25° data. If 0.1° isn't available the script
  falls back to 0.25° automatically.
- Terrain contour lines (1000/2000/3000 m) are drawn if ECMWF's orography field is available.
- Data: ECMWF open data, CC-BY-4.0 (attribution is printed on each map).

## Local test

```
pip install -r pipeline/requirements.txt
python tests/synthetic.py        # fake data → site/data
python -m http.server -d site    # open http://localhost:8000
```

## Notes

- The APK is signed with a key stored in the repo (`android/app/snowcast.jks`) so new builds
  install over old ones. Fine for a personal app; make a new private key if you ever publish it.
- The app itself rarely needs rebuilding: it just loads the website, which updates daily.
- GitHub pauses schedules in public repos after 60 days without commits; the workflow
  re-enables itself on every run to prevent that.
