import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d import Axes3D

# تنظیم سبک نمودار
plt.style.use('seaborn-v0_8-darkgrid')

# ===== نمودار اول: Control Input =====
print("در حال ایجاد نمودار Control Input...")

fig1, axes = plt.subplots(4, 1, figsize=(12, 9))
fig1.suptitle('Control Input', fontsize=16, fontweight='bold')

time = np.linspace(16, 16.5, 2000)

# تولید سیگنال‌های کنترلی با فرکانس بالا (شبیه PWM)
for i in range(4):
    # سیگنال پایه + نویز
    base_signal = 10 + 5*np.sin(60*time + i*np.pi/4)
    noise = 0.3*np.random.normal(0, 1, len(time))
    omega = base_signal + noise
    
    # رسم با خط آبی باریک
    axes[i].plot(time, omega, color='#0066cc', linewidth=0.7, alpha=0.9)
    axes[i].set_ylabel(f'Ω₍{i+1}₎ [rad/s]', fontsize=11, fontweight='bold')
    axes[i].set_xlim(16, 16.5)
    axes[i].set_ylim(0, 20)
    axes[i].grid(True, alpha=0.3, linestyle='--')
    
    if i == 3:
        axes[i].set_xlabel('time (s)', fontsize=11, fontweight='bold')

plt.tight_layout()
plt.savefig('control_input_improved.png', dpi=300, bbox_inches='tight')
print("✓ نمودار Control Input ذخیره شد: control_input_improved.png")
plt.show()

# ===== نمودار دوم: Position of Quadcopter =====
print("\nدر حال ایجاد نمودار Position of Quadcopter...")

fig2 = plt.figure(figsize=(11, 9))
ax = fig2.add_subplot(111, projection='3d')

# تولید مسیر پیچیده (شبیه فرود با انحراف)
t = np.linspace(0, 10, 800)

# مسیر سرپیچ‌شده در صفحه x-y
x = 8 * np.sin(0.6*t) * np.cos(0.3*t)
y = 8 * np.sin(0.6*t) * np.sin(0.3*t)
z = 10 - 0.8*t  # فرود تدریجی

# رسم با خط آبی باریک
ax.plot(x, y, z, color='#0066cc', linewidth=1.2, alpha=0.85, label='Position of Quadcopter')

# نقطه شروع (سبز درخشان)
ax.scatter([x[0]], [y[0]], [z[0]], color='#00cc00', s=150, marker='o', 
          edgecolors='darkgreen', linewidths=2, label='Starting Point', zorder=5)

# نقطه پایان (قرمز)
ax.scatter([x[-1]], [y[-1]], [z[-1]], color='#ff3333', s=120, marker='s', 
          edgecolors='darkred', linewidths=1.5, label='End Point', zorder=5)

ax.set_xlabel('X (m)', fontsize=11, fontweight='bold')
ax.set_ylabel('Y (m)', fontsize=11, fontweight='bold')
ax.set_zlabel('Z (m)', fontsize=11, fontweight='bold')
ax.set_title('Position of Quadcopter', fontsize=14, fontweight='bold', pad=20)

ax.legend(fontsize=10, loc='upper left')
ax.grid(True, alpha=0.3)

# تنظیم زاویه نمایش (بهتر از پیش‌فرض)
ax.view_init(elev=20, azim=45)

plt.tight_layout()
plt.savefig('quadcopter_position_improved.png', dpi=300, bbox_inches='tight')
print("✓ نمودار Position ذخیره شد: quadcopter_position_improved.png")
plt.show()

print("\n" + "="*50)
print("✓ هر دو نمودار با موفقیت ایجاد شدند!")
print("="*50)