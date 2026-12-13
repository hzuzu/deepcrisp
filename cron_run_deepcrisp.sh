#!/bin/bash -l

# Explicit sourcing for module system (if -l doesn't work)
source /etc/profile.d/modules.sh 2>/dev/null || source /etc/profile

# Load module
ml deepcrisp/1.0

# Set PATH
PATH="/usr/local/bin:$PATH"

# Site settings (DEEPCRISP_* and LIMS_* variables, see config.py)
[ -f "$HOME/.deepcrisp_env" ] && source "$HOME/.deepcrisp_env"

# Add timestamp and error handling
echo "=== Checker run: $(date) ===" 
python "${DEEPCRISP_TOOLS_DIR:-$(dirname "$0")}/checker.py"
EXIT_CODE=$?

if [ $EXIT_CODE -ne 0 ]; then
    echo "ERROR: checker.py failed with exit code $EXIT_CODE"
    exit $EXIT_CODE
fi

echo "Completed successfully"