// Figures open at full size, because their labels are too small on a phone.
document.addEventListener("DOMContentLoaded", () => {
  document.querySelectorAll('main img:not(.logo):not([src*="badge"]):not([src*="shields.io"])')
    .forEach((img) => {
      if (img.closest("a")) return;
      const link = document.createElement("a");
      link.href = img.src;
      img.replaceWith(link);
      link.append(img);
    });
});
