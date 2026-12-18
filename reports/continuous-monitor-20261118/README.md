# Active TL1A monitor
Poll registered jobs every 30 seconds, checking platform status AND pod status AND history logs.
Events and heartbeats are on this shared directory; events are durable and de-duplicated.
Per-run archive workers recover completed outputs with file-count/size/SHA checks.
Current conversation consumes these events while active. This daemon does NOT wake an ended Codex conversation.
Scientific iteration requires agent review, not blind resubmission or relaxed thresholds.
Register next authorized run in jobs.json. Do not create duplicate submissions on uncertain responses.
