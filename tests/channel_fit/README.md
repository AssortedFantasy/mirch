# What does a channel fit guarantee?

Start from the [channel challenge](../../docs/research/integrity.md#challenge-a-channel-fit).
Replay from the repository root with a built binary. The Python module and
examples use only the standard library.

```sh
python3 tests/channel_fit/check.py out/mirch --report
PYTHONPATH=python python3 examples/python/channel.py out/mirch
```

Use the [fit contract](../../docs/ports.md#drive-a-channel-in-transient)
to identify the DC assumption and certified range. Test withheld frequencies
and time of first arrival independently. A passive fit can still move the
receiver crossing. Change the termination and repeat with the same fit.

## Earlier experiments

[Case histories, failure analyses and replay commands](../../docs/history/channel_fit.md)
