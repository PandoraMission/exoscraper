# 0.2.2
- Added support for Astropy versions >=5.3.3 and <8.0, including Astropy 7.x
- Added Astropy compatibility coverage and Python 3.11 to the test matrix
- Updated the batman-package dependency to 2.5.2
- Pinned the flake8 and pytest workflows to ubuntu-24.04

# 0.2.1
- Added additional catches for reference links in Planet class to handle nonstandard references
- Changed astropy dependency to >=5.3.3 to be compatible with pandorasat dependencies

# 0.2.0
- Added ability to model system timeseries
- Added distributions to each system parameter to enable sampling
- Restructured classes to nest planets within stars that are nested within the system