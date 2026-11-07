import matplotlib.pyplot as plt

# adjust style
facecolor = "#fcfcfc"
plt.rcParams["figure.facecolor"] = facecolor
plt.rcParams["axes.facecolor"] = facecolor
plt.rcParams["font.family"] = "sans-serif"
plt.rcParams["font.sans-serif"] = ["Lato"]

# setup figure
fig, ax = plt.subplots(figsize=(6, 6))

# number of zeta cells in each direction
nx, ny = 3, 3
# colors for each node type
colors = dict(z="0.4", u="mediumseagreen", v="darkorange")

# plot cell boundaries
for i in range(nx + 1):
    ax.plot([i, i], [0, ny], color="0.4", lw=1.5, zorder=1)
for j in range(ny + 1):
    ax.plot([0, nx], [j, j], color="0.4", lw=1.5, zorder=1)

# plot nodes for each cell
for i in range(nx):
    for j in range(ny):
        # zeta nodes at cell centers
        ax.plot(
            i + 0.5,
            j + 0.5,
            "o",
            color=colors["z"],
            markersize=12,
            markeredgecolor="k",
            zorder=3,
        )
        # u nodes on western faces
        ax.plot(
            i,
            j + 0.5,
            ">",
            color=colors["u"],
            markersize=12,
            markeredgecolor="k",
            zorder=3,
        )
        # v nodes on southern faces
        ax.plot(
            i + 0.5,
            j,
            "^",
            color=colors["v"],
            markersize=12,
            markeredgecolor="k",
            zorder=3,
        )

# shade central cell
ic, jc = 1, 1
ax.fill(
    [ic, ic + 1, ic + 1, ic],
    [jc, jc, jc + 1, jc + 1],
    color="dodgerblue",
    alpha=0.15,
    zorder=0,
)
# label central cell nodes
labels = [
    (ic + 0.5, jc + 0.5 + 0.15, r"$\zeta_{i,j}$"),
    (ic, jc + 0.5 + 0.15, r"$U_{i,j}$"),
    (ic + 1, jc + 0.5 + 0.15, r"$U_{i+1,j}$"),
    (ic + 0.5, jc + 0.15, r"$V_{i,j}$"),
    (ic + 0.5, jc + 1.15, r"$V_{i,j+1}$"),
]
for x, y, label in labels:
    ax.text(
        x,
        y,
        label,
        fontsize=12,
        color="k",
        ha="center",
        va="center",
        zorder=4,
    )

# proxy artists for legend
handles = [
    ax.plot([], [], "o", color=colors["z"], markeredgecolor="k", ms=10)[0],
    ax.plot([], [], ">", color=colors["u"], markeredgecolor="k", ms=10)[0],
    ax.plot([], [], "^", color=colors["v"], markeredgecolor="k", ms=10)[0],
]
# add legend
ax.legend(
    handles,
    [r"$\zeta$ nodes", r"$U$ nodes", r"$V$ nodes"],
    loc="upper center",
    bbox_to_anchor=(0.5, 0.0),
    ncol=3,
    frameon=False,
    fontsize=12,
)

# adjust axes
ax.set_xlim(-0.25, nx + 0.25)
ax.set_ylim(-0.25, ny + 0.25)
ax.set_aspect("equal")
ax.axis("off")
fig.tight_layout()
plt.show()
