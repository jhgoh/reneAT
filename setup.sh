# source this file:  source /path/to/reneAT/setup.sh
# Puts reneAT/python on PYTHONPATH and the `reneat` command on PATH.
# Activate an environment with uproot/awkward/numpy/matplotlib first (the ratpac4 environment from environment.yml, shared with renesim rat4.4.x).
_RENEAT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export PYTHONPATH=$_RENEAT/python${PYTHONPATH:+:$PYTHONPATH}
export PATH=$_RENEAT/bin:$PATH
# Site settings kept out of git (e.g. RENE_RUNSHEET, the run-sheet URL): <reneAT>/site.sh
[ -f "$_RENEAT/site.sh" ] && source "$_RENEAT/site.sh"
unset _RENEAT
