const FEED_RANGE = 0.0160:0.0001:0.0720
const KILL_RANGE = 0.0540:0.0001:0.0720

function fixed_axis!(ax)
    for interaction in (:rectanglezoom, :scrollzoom, :dragpan, :limitreset)
        deregister_interaction!(ax, interaction)
    end
end

function pattern_map(panel, selected, height)
    ax = Axis(panel[2,1]; xlabel="Kill k", ylabel="Feed F", xlabelsize=12, ylabelsize=12,
              xticklabelsize=10, yticklabelsize=10, xticks=[0.056,0.062,0.068],
              yticks=[0.02,0.04,0.06], xlabelpadding=1, ylabelpadding=2, height)
    limits!(ax, extrema(KILL_RANGE)..., extrema(FEED_RANGE)...)
    fixed_axis!(ax)
    for (name, p) in pairs(PRESETS)
        point = Point2f(p.k, p.F)
        left = name in (:Stripes, :Spots, :Coral)
        scatter!(ax, [point]; color=PLAY.purple, markersize=5)
        text!(ax, [point]; text=[string(name)], color=PLAY.text, fontsize=11,
              align=(left ? :right : :left, :center), offset=(left ? -6 : 6, 0))
    end
    scatter!(ax, selected; color=PLAY.red, strokecolor=PLAY.panel, strokewidth=1, markersize=10)
    ax
end

function knob(grid, row, title, values, initial)
    Label(grid[row,1], title; fontsize=14, halign=:left)
    slider = Slider(grid[row,2]; range=values, startvalue=initial)
    Label(grid[row,3], lift(string, slider.value); fontsize=13, color=PLAY.muted, halign=:right)
    slider
end

function controls!(panel, current, name, compact)
    colsize!(panel, 1, Relative(1))
    play_section!(panel, 1, "Pattern map")
    mapax = pattern_map(panel, current, compact ? 105 : 155)
    play_section!(panel, 3, "Presets")
    grid = GridLayout(panel[4,1])
    buttons = map(keys(PRESETS)) do key
        i = findfirst(==(key), keys(PRESETS))
        row, col = fldmod1(i, 3)
        color = lift(n -> n == key ? PLAY.purple : PLAY.grid, name)
        ink = lift(n -> n == key ? PLAY.bg : PLAY.text, name)
        Button(grid[row,col]; label=string(key), fontsize=14, labelcolor=ink,
               buttoncolor=color, width=Relative(1), padding=(4,4,5,5))
    end
    rowgap!(grid, 5)
    colgap!(grid, 5)
    play_section!(panel, 5, "Knobs")
    knobs = GridLayout(panel[6,1])
    feed = knob(knobs, 1, "Feed F", FEED_RANGE, PRESETS.Stripes.F)
    kill = knob(knobs, 2, "Kill k", KILL_RANGE, PRESETS.Stripes.k)
    speed = knob(knobs, 3, "Speed", 4:4:96, 32)
    colsize!(knobs, 2, Auto(false))
    colsize!(knobs, 3, Fixed(46))
    colgap!(knobs, 8)
    rowgap!(knobs, compact ? 5 : 9)
    reset = Button(panel[7,1]; label="Reset", width=Relative(1), fontsize=14, padding=(5,5,5,5))
    Label(panel[8,1], "Feed brings fresh chemical in. Kill washes the bright chemical away.";
          word_wrap=true, tellwidth=false, halign=:left, justification=:left,
          color=PLAY.muted, fontsize=14)
    rowgap!(panel, compact ? 5 : 9)
    rowgap!(panel, 2, compact ? 8 : 17)
    rowgap!(panel, 4, compact ? 8 : 17)
    (; mapax, presets=NamedTuple{keys(PRESETS)}(buttons), feed, kill, speed, reset)
end

function refresh!(s, steps)
    s.field[] = view(s.sim.integrator.u, :, :, 2)
    time = round(Int, s.sim.integrator.t)
    solver = nameof(typeof(s.sim.integrator.alg))
    s.status[] = "$(s.name[]) · t = $time · $solver, $steps steps per frame"
end

function advance!(s::NamedTuple)
    steps = advance!(s.sim, s.controls.speed.value[])
    refresh!(s, steps)
    steps
end

function wire_controls!(s)
    c = s.controls
    onany(c.feed.value, c.kill.value) do F, k
        set_params!(s.sim; F, k)
        s.current[] = Point2f(k, F)
        name = findfirst(==((; F, k)), PRESETS)
        s.name[] = something(name, :Custom)
        refresh!(s, 0)
    end
    function move_point(k, F)
        set_close_to!(c.feed, F)
        set_close_to!(c.kill, k)
    end
    for (key, button) in pairs(c.presets)
        on(button.clicks) do _
            p = PRESETS[key]
            move_point(p.k, p.F)
        end
    end
    on(c.reset.clicks) do _
        reset!(s.sim)
        refresh!(s, 0)
    end
    radius = max(2, size(s.field[],1)*0.021)
    cursor = Observable(Point2f[])
    scatter!(s.ax, cursor; markersize=2radius, markerspace=:data, color=(PLAY.red,0.12),
             strokecolor=(PLAY.red,0.85), strokewidth=1.5)
    dragging = Ref(false)
    function paint()
        point = Point2f(mouseposition(s.ax.scene))
        cursor[] = [point]
        drop!(s.sim, point..., radius)
        s.field[] = view(s.sim.integrator.u, :, :, 2)
    end
    on(events(s.ax).mousebutton; priority=2) do event
        event.button == Mouse.left || return Consume(false)
        if event.action == Mouse.release && dragging[]
            dragging[] = false
            cursor[] = Point2f[]
        elseif event.action == Mouse.press && is_mouseinside(c.mapax.scene)
            move_point(mouseposition(c.mapax.scene)...)
        elseif event.action == Mouse.press && is_mouseinside(s.ax.scene)
            dragging[] = true
            paint()
        else
            return Consume(false)
        end
        Consume(true)
    end
    on(events(s.ax).mouseposition; priority=2) do _
        dragging[] || return Consume(false)
        if is_mouseinside(s.ax.scene)
            paint()
        else
            cursor[] = Point2f[]
        end
        Consume(true)
    end
end

"""
    build_explorer(; n=256, seed=19, size=(1200,720))

Build the field, pattern map and controls without opening a window. Returns
`(; fig, state)`. Call `advance!(state)` to advance by one Speed setting.
"""
function build_explorer(; n=256, seed=19, size=(1200,720))
    with_theme(juliaplay_theme(accent=PLAY.purple)) do
        fig, ax, panel, status = play_figure("GrayScott",
            "Drag to drop a chemical. Watch the bright edges grow, bend and split.";
            accent=PLAY.purple, size)
        colsize!(fig.layout, 2, Fixed(round(Int, size[1]*0.30)))
        sim = GrayScottSim(; n, seed)
        field = Observable(view(sim.integrator.u, :, :, 2))
        heatmap!(ax, 1:n, 1:n, field; colormap=play_colormap(PLAY.purple),
                 colorrange=(0.015,0.46), interpolate=true)
        limits!(ax, 0.5, n+0.5, 0.5, n+0.5)
        fixed_axis!(ax)
        name = Observable(:Stripes)
        current = Observable(Point2f(sim.integrator.p.k, sim.integrator.p.F))
        controls = controls!(panel, current, name, size[2] <= 620)
        state = (; sim, ax, status, field, name, current, controls)
        wire_controls!(state)
        refresh!(state, 0)
        (; fig, state)
    end
end

"""
    explore()

Open the live simulation with the active interactive Makie backend. Drag to
paint chemical v or click the pattern map to change rates while it grows.
"""
function explore()
    fig, state = build_explorer()
    display(fig)
    while events(fig).window_open[]
        advance!(state)
        sleep(1/30)
    end
    nothing
end

"""
    demo(path = "demo.gif")

Record six seconds of branching stripes growing from five seeds, at 960 × 576 and 20 fps.
Activate a Makie backend before recording.
"""
function demo(path="demo.gif")
    fig, state = build_explorer(; size=(960,576))
    set_close_to!(state.controls.speed, 8)
    mkpath(dirname(abspath(path)))
    record(fig, path, 1:120; framerate=20, px_per_unit=1) do frame
        frame == 49 && set_close_to!(state.controls.speed, 24)
        frame == 89 && set_close_to!(state.controls.speed, 80)
        frame > 1 && advance!(state)
    end
    path
end
