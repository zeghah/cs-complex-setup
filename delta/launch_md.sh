#!/bin/bash
# launch_all.sh - Start everything

# Submit initial jobs
for prod in prod_1 prod_2 prod_3; do
    job_script="${prod}_job.sh"
    sed "s|REPLACE_PROD_DIR|$(pwd)/$prod|g" md_job_single.sh | \
    sed "s|REPLICA_NAME|$prod|g" > "$job_script"
    chmod +x "$job_script"
    sbatch "$job_script"
    echo "Submitted $prod"
done

echo ""
echo "Starting watchdog in background..."

# Start watchdog in background (keeps running on login node)
nohup ./md_watchdog.sh > watchdog.log 2>&1 &

echo "Watchdog PID: $!"
echo "Monitor with: tail -f watchdog.log"
