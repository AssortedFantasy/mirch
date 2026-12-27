"""Select a low-loss charge region, and exploit order along a series path."""
from collections import defaultdict, deque
from fractions import Fraction as Q


def path_bound(net, region, clip):
    """Comparison to an insulated path with descending initial voltages."""
    if len(region) < 2:
        return None
    near = defaultdict(set)
    for e in net.edges:
        if e.a != e.b and e.a in region and e.b in region:
            near[e.a].add(e.b)
            near[e.b].add(e.a)
    node, previous = net.target, None
    ordered, level = [], clip
    while node:
        level = min(level, net.initial[node][0])
        ordered.append((node,level))
        rest = near[node] - {previous}
        if len(rest) > 1:
            return None
        previous, node = node, next(iter(rest), None)
    if len(ordered) != len(region):
        return None

    # The smallest weighted mean uses minimum C above that mean and
    # maximum C below it. Enumerate just the possible split locations.
    mass = sum(net.cmax[p] for p,_ in ordered)
    moment = sum(net.cmax[p]*v for p,v in ordered)
    result = moment/mass
    for p,v in ordered:
        delta = net.cmin[p]-net.cmax[p]
        moment += delta*v
        mass += delta
        result = min(result, moment/mass)
    return result


def tree_cut(root, region, costs, edges):
    """Linear-time exact minimum of an additive score on rooted trees."""
    parent = {root: None}
    order = [root]
    for p in order:
        for q in edges[p]:
            if q not in region or q == parent[p]:
                continue
            if q in parent:
                return None
            parent[q] = p
            order.append(q)
    scores = costs.copy()
    for q in reversed(order[1:]):
        p = parent[q]
        scores[p] += min(edges[p][q], scores[q])
    cut = {root}
    for q in order[1:]:
        p = parent[q]
        if p in cut and scores[q] < edges[p][q]:
            cut.add(q)
    return cut


def min_cut(root, region, costs, edges):
    """Directed min-cut for the additive surrogate. Use integer residuals
    only to pick a region. The verifier charges every edge at full precision.
    """
    tree = tree_cut(root,region,costs,edges)
    if tree is not None:
        return tree
    residual = defaultdict(dict)
    sink = None

    def add(p,q,weight):
        residual[p][q] = residual[p].get(q,0) + int(weight * (1 << 96))
        residual[q].setdefault(p,0)

    for p in region:
        add(p,sink,costs[p])
        for q,w in edges[p].items():
            if q in region:
                add(p,q,w)
    while True:
        # Build the residual level graph, then send a blocking flow
        # through its shortest paths. No recursion on deep transistor stacks.
        level = {root:0}
        queue = deque([root])
        while queue:
            p = queue.popleft()
            for q,w in residual[p].items():
                if w > 0 and q not in level:
                    level[q] = level[p]+1
                    queue.append(q)
        if sink not in level:
            return set(level)
        nexts = {p:[q for q in residual[p] if level.get(q) == level[p]+1] for p in level}
        path = [root]
        while path:
            p = path[-1]
            if p is sink:
                amount = min(residual[a][b] for a,b in zip(path,path[1:]))
                for a,b in zip(path,path[1:]):
                    residual[a][b] -= amount
                    residual[b][a] += amount
                path = [root]
            elif not nexts[p]:
                path.pop()
                if path:
                    nexts[path[-1]].pop()
            elif residual[p][nexts[p][-1]] == 0:
                nexts[p].pop()
            else:
                path.append(nexts[p][-1])


def partitions(net, graph, clip):
    """Try including all potentially reachable stores, none or a graph cut."""
    y = net.target
    region, todo = {y}, [y]
    while todo:
        for q in graph[todo.pop()]:
            if q in net.cap and q not in region:
                region.add(q)
                todo.append(q)
    yield region
    if len(region) == 1:
        return
    yield {y}
    if len(region) == 2:
        return
    # Charging each included hidden node as if it were the first one
    # connected overestimates its loss. Compare that additive cost (A)
    # to allowing the worst outward current over the requested horizon.
    cy = net.cmin[y]
    costs = {}
    for p in region:
        cold = max(Q(0), clip-net.initial[p][0])
        penalty = cy * cold * net.cmax[p] / (cy+net.cmax[p])
        costs[p] = net.outgoing[p] + penalty / net.stop
        costs[p] += sum(w for q,w in graph[p].items() if q not in region)
    cut = min_cut(y,region,costs,graph)
    if 1 < len(cut) < len(region):
        yield cut
