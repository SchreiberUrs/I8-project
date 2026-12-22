# S3 full run

The owner approved the full run. The notebook was plugged in, with automatic sleep on AC already disabled and the lid left open.

Ubuntu working directory is /home/us13/i8theta. The driver assigns work dynamically across nine workers. Existing completed units are kept.

    python3 run_all.py --workers 9

Detached launch in Ubuntu, from any directory:

    tmux new-session -d -s i8-s3 -n compute -c /home/us13/i8theta '/bin/bash .s3-full.sh'

The driver writes to /home/us13/i8theta/.s3-full.log. Use the same detached command to resume after an interruption once the original session has ended.

Launch requested at 2026-11-22T14:25:06.3302825Z UTC.

In the same tmux session, the status and collection command is:

    tmux new-window -d -t i8-s3 -n record -c /home/us13/i8theta 'exec python3 -u .s3-record.py >> .s3-record.log 2>&1'

Run the compute command first and this command second when resuming after a restart. While the session is active, the status process updates STATE.json and collects the results into the s3-run results folder when all 6720 units are complete. The Windows power settings were already suitable and no restoration is needed.
