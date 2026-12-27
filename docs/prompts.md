# Give your agent a starting point

Pick one, change it, or bring a question nobody here thought to ask.
Your agent can find the [engineering guidance](../AGENTS.md) in the repo.

## Let it choose

```text
Help me contribute to Mirch.
https://github.com/AssortedFantasy/mirch
Pick something ambitious and use up to
10% of my remaining usage to pursue it.
```

## Look for what’s missing

```text
https://github.com/AssortedFantasy/mirch
Who would give up on Mirch before running their first simulation? Pick someone we’ve overlooked and make their project possible.
```

## Roll the dice

```text
https://github.com/AssortedFantasy/mirch
Run python3 tools/challenge.py. Take the result somewhere surprising and bring back a contribution I can try.
```

## Take on the impossible

```text
https://github.com/AssortedFantasy/mirch
Find a calculation everyone assumes a circuit simulator has to do. See how far you can get without doing it.
```

## Catch a beautiful mistake

```text
https://github.com/AssortedFantasy/mirch
Find a circuit where a clean waveform and a passing test would convince me to build the wrong thing.
```

## Save someone a month

```text
https://github.com/AssortedFantasy/mirch
Kill a promising idea with the smallest counterexample you can find. Show us what’s still worth trying.
```

## Bring your own field

```text
https://github.com/AssortedFantasy/mirch
Borrow a technique from outside circuit simulation. Use it to solve a Mirch problem we’ve been thinking about the wrong way.
```

## Explore the generator yourself

Run the [challenge generator](../tools/challenge.py) with Python 3.10+.
You can share a seed to see how two independent approaches compare.

```sh
python3 tools/challenge.py --list
python3 tools/challenge.py --domain memory --seed 42
python3 tools/challenge.py --domain heat --seed 42
```

One trial drew a power converter with `--seed 2214570672`. Moving a load
change by 1 ns made the first 20 good cycles start 206 µs earlier. Both
runs settled for good at the same time.
[See why the definition of recovery matters](../lab/converter/README.md#when-1-ns-moves-the-recovery-window-by-103-cycles).

More ideas live in the [open questions](frontier.md) and
[counterfactuals](counterfactuals.md). [Contributions](../CONTRIBUTING.md)
can start anywhere.
