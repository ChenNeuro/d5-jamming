#!/bin/bash
# Find Windows host IP and test clash proxy at :7897
HOST_IP=$(ip route show default | awk '{print $3}')
echo "host gateway: $HOST_IP"
echo "== test proxy speed (10s) =="
curl -sS -x "http://${HOST_IP}:7897" -o /dev/null \
  -w 'speed: %{speed_download} bytes/s, downloaded: %{size_download}\n' --max-time 10 \
  https://codeload.github.com/lefttosolve2/open-math-agents/tar.gz/refs/heads/main || echo "proxy curl failed"
echo "== test proxy raw (5s) =="
curl -sS -x "http://${HOST_IP}:7897" -o /dev/null \
  -w 'speed: %{speed_download} bytes/s\n' --max-time 5 \
  https://raw.githubusercontent.com/lefttosolve2/open-math-agents/main/README.md || echo "proxy curl failed"
echo "== test git via proxy (ls-remote) =="
curl -sS -x "http://${HOST_IP}:7897" -o /dev/null \
  -w 'speed: %{speed_download} bytes/s\n' --max-time 8 \
  https://github.com/lefttosolve2/open-math-agents.git/info/refs?service=git-upload-pack || echo "git endpoint failed"
